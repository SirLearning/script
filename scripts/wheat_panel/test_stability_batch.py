import copy
import json
import os
import sys
from pathlib import Path

import pytest

sys.path.insert(0, str(Path(__file__).resolve().parent))

import stability_batch as sb
import stability_pilot as sp


def _labels(config_path):
    rows = [line.split() for line in Path(config_path).read_text().splitlines()]
    donors = [row[0] for row in rows if row[1] == "D"]
    recipients = [row[0] for row in rows if row[1] == "R"]
    return donors, recipients


def _chunkcounts_text(donors, recipients, prefix):
    seed = sum(ord(char) for char in Path(prefix).parent.name) % 13
    lines = ["Recipient\t" + "\t".join(donors)]
    for i, recipient in enumerate(recipients):
        values = [1.0 + seed * 0.02 + i * 0.01 + j * 0.001 for j in range(len(donors))]
        lines.append(recipient + "\t" + "\t".join(f"{value:.6f}" for value in values))
    return "\n".join(lines) + "\n"


def _chunkcounts_rows_text(donors, recipients, rows):
    lines = ["Recipient\t" + "\t".join(donors)]
    for recipient, row in zip(recipients, rows):
        lines.append(recipient + "\t" + "\t".join(row))
    return "\n".join(lines) + "\n"


def _condition_command(donors, combination_id="chr1A:lr24:full:100:0.01"):
    return {
        "window": "chr1A",
        "panel": "lr24",
        "density": "full",
        "ne": 100.0,
        "mu": 0.01,
        "ne_text": sb.official._param_text(100.0),
        "mu_text": sb.official._param_text(0.01),
        "combination_id": combination_id,
        "donors": list(donors),
    }


def _emprobs_text(recipients, ne, mu, prefix):
    seed = sum(ord(char) for char in Path(prefix).parent.name) % 17
    lines = []
    for i, recipient in enumerate(recipients):
        loglike = -100.0 - i * 0.25 - seed * 0.1
        lines.append(f"EMPAR for {recipient}")
        lines.append(f"0 {loglike:.10f} {ne:.10f} {mu:.10f}")
    return "\n".join(lines) + "\n"


def _probe_stdout(cp_argv, donors, recipients, ne, mu):
    lines = ["Running in cp mode", *cp_argv[1:]]
    lines.extend(
        [
            f"  num donor pops = {len(donors)}",
            f"  Using individuals [1 - {len(recipients)}] as recipients",
            "  Number of EM-runs = 0",
            f"  N_e value = {ne:.6f}",
            f"  Global mutation value = {mu:.6f}",
            "ChromoPainter completed successfully.",
        ]
    )
    return "\n".join(lines) + "\n"


def _probe_resources(cp_argv, exit_status=0):
    return "\n".join(
        [
            f'Command being timed: "{" ".join(cp_argv)}"',
            "User time (seconds): 0.10",
            "System time (seconds): 0.02",
            "Percent of CPU this job got: 99%",
            "Elapsed (wall clock) time (h:mm:ss or m:ss): 0:00.12",
            "Maximum resident set size (kbytes): 4096",
            f"Exit status: {exit_status}",
        ]
    ) + "\n"


class _FakePopen:
    calls = []
    write_emprobs = True
    next_pid = 800000
    last_cwd = None

    def __init__(self, args, stdout, stderr, **kwargs):
        cp_argv = list(args[2:])
        self.args = list(args)
        _FakePopen.last_cwd = kwargs.get("cwd")
        self.pid = _FakePopen.next_pid
        _FakePopen.next_pid += 1
        self.returncode = None
        _FakePopen.calls.append(cp_argv)
        donors, recipients = _labels(cp_argv[4])
        ne = float(cp_argv[10])
        mu = float(cp_argv[12])
        prefix = cp_argv[24]
        os.write(stdout, _probe_stdout(cp_argv, donors, recipients, ne, mu).encode())
        os.write(stderr, _probe_resources(cp_argv).encode())
        chunk_path = Path(prefix + ".chunkcounts.out")
        with chunk_path.open("x") as handle:
            handle.write(_chunkcounts_text(donors, recipients, prefix))
        os.chmod(chunk_path, 0o600)
        if self.write_emprobs:
            em_path = Path(prefix + ".EMprobs.out")
            with em_path.open("x") as handle:
                handle.write(_emprobs_text(recipients, ne, mu, prefix))
            os.chmod(em_path, 0o600)
        for suffix, payload in {
            ".chunklengths.out": "chunklengths\n",
            ".mutationprobs.out": "mutationprobs\n",
            ".prop.out": "prop\n",
            ".regionchunkcounts.out": "regionchunkcounts\n",
            ".regionsquaredchunkcounts.out": "regionsquaredchunkcounts\n",
            ".samples.out.gz": "samples\n",
        }.items():
            path = Path(prefix + suffix)
            with path.open("x") as handle:
                handle.write(payload)
            os.chmod(path, 0o600)
        self.returncode = 0

    def wait(self, timeout=None):
        return self.returncode

    def poll(self):
        return self.returncode


class _MissingEM(_FakePopen):
    write_emprobs = False


def _patch_constants(monkeypatch, ready):
    for name, value in ready["constants"].items():
        monkeypatch.setattr(sb, name, value)


@pytest.fixture(scope="module")
def ready(tmp_path_factory):
    base = tmp_path_factory.mktemp("r88_batch")
    run_root = base / "run"
    run_root.mkdir(mode=0o700)
    os.chmod(run_root, 0o700)
    audit = run_root / "audit_v3"
    audit.mkdir(mode=0o700)
    os.chmod(audit, 0o700)
    pilot_root = run_root / "pilot_v1"
    payload = sp.build_pilot(pilot_root, run_root)
    first = payload["first_command"]
    patch = pytest.MonkeyPatch()
    patch.setattr(sp.subprocess, "Popen", _FakePopen)
    patch.setattr(sp.os, "readlink", lambda path: str(first["probe_dir"]))
    try:
        sp._execute_first(payload, first)
    finally:
        patch.undo()
    status_path = Path(first["status_path"])
    chunk_path = Path(first["chunkcounts_path"])
    em_path = Path(first["emprob_path"])
    probe_dir = Path(first["probe_dir"])
    manifest_path = pilot_root / "manifest.json"
    readback_path = probe_dir / "independent_readback.json"
    chunk_sha = sb.si.sha256_file(chunk_path)
    em_sha = sb.si.sha256_file(em_path)
    status_sha = sb.si.sha256_file(status_path)
    manifest_sha = sb.si.sha256_file(manifest_path)
    readback = {
        "format": sb.FIRST_READBACK_FORMAT,
        "kind": "independent_readback",
        "all_checks_pass": True,
        "checks": {"synthetic_readback_check": True},
        "combination_id": first["combination_id"],
        "probe_dir": str(probe_dir),
        "argv_sha256": first["argv_sha256"],
        "time_argv_sha256": first["time_argv_sha256"],
        "chunkcounts": {"sha256": chunk_sha},
        "emprobs": {"sha256": em_sha},
        "manifest": {"sha256": manifest_sha},
        "runner": {"sha256": sb.RUNNER_IMPL_SHA},
        "run_result": {"status": "COMPLETE", "exit": 0},
        "outputs": [
            {
                "name": path.name,
                "bytes": path.stat().st_size,
                "sha256": sb.si.sha256_file(path),
            }
            for path in sorted(probe_dir.iterdir(), key=lambda item: item.name)
            if path.name != readback_path.name
        ],
    }
    with readback_path.open("x") as handle:
        handle.write(sp._json_text(readback))
    os.chmod(readback_path, 0o600)
    readback_sha = sb.si.sha256_file(readback_path)
    return {
        "run_root": run_root,
        "pilot_root": pilot_root,
        "payload": payload,
        "first": first,
        "manifest_sha": manifest_sha,
        "status_sha": status_sha,
        "chunk_sha": chunk_sha,
        "em_sha": em_sha,
        "readback_sha": readback_sha,
        "constants": {
            "SOURCE_MANIFEST_SHA": manifest_sha,
            "FIRST_STATUS_SHA": status_sha,
            "FIRST_CHUNKCOUNTS_SHA": chunk_sha,
            "FIRST_EMPROBS_SHA": em_sha,
            "FIRST_READBACK_SHA": readback_sha,
        },
    }


def test_preflight_verifies_first_and_plans_only_23(ready, monkeypatch):
    _patch_constants(monkeypatch, ready)
    out = ready["run_root"] / "batch_preflight"
    calls = []

    def forbidden_popen(*args, **kwargs):
        calls.append((args, kwargs))
        raise AssertionError("dry preflight invoked ChromoPainter")

    monkeypatch.setattr(sb.subprocess, "Popen", forbidden_popen)
    plan = sb.run_remaining(
        out,
        execute=False,
        pilot_root=ready["pilot_root"],
        run_root=ready["run_root"],
    )
    assert plan["cp_invoked"] is False
    assert plan["executed"] is False
    assert plan["full_combination_count"] == 24
    assert plan["remaining_combination_count"] == 23
    assert len(plan["commands"]) == 23
    assert plan["commands"][0]["batch_index"] == 1
    assert plan["commands"][-1]["batch_index"] == 23
    assert sp.FIRST_COMBINATION_ID not in {
        command["combination_id"] for command in plan["commands"]
    }
    assert plan["first_probe"]["read_only"] is True
    assert plan["first_probe"]["rerun"] is False
    assert plan["first_probe"]["readback_output_count"] == 11
    assert plan["batch_script"] == sb._batch_script_entry()
    assert not out.exists()
    assert calls == []
    assert ready["constants"]["SOURCE_MANIFEST_SHA"] == sb.si.sha256_file(
        ready["pilot_root"] / "manifest.json"
    )
    assert ready["constants"]["FIRST_STATUS_SHA"] == sb.si.sha256_file(
        Path(ready["first"]["status_path"])
    )


def test_mock_full_batch_success_and_metrics(ready, monkeypatch):
    _patch_constants(monkeypatch, ready)
    out = ready["run_root"] / "batch_mock_success"
    old_manifest_sha = sb.si.sha256_file(ready["pilot_root"] / "manifest.json")
    old_status_sha = sb.si.sha256_file(Path(ready["first"]["status_path"]))
    _FakePopen.calls.clear()
    _FakePopen.write_emprobs = True
    monkeypatch.setattr(sb.subprocess, "Popen", _FakePopen)
    monkeypatch.setattr(sb.os, "readlink", lambda path: _FakePopen.last_cwd)
    result = sb.run_remaining(
        out,
        execute=True,
        pilot_root=ready["pilot_root"],
        run_root=ready["run_root"],
    )
    assert result["executed"] == 23
    assert len(_FakePopen.calls) == 23
    assert len(list((out / "probes").iterdir())) == 23
    assert (out / sb.BATCH_MANIFEST_NAME).is_file()
    assert (out / sb.BATCH_SUMMARY_NAME).is_file()
    assert (out / sb.BATCH_VECTOR_TSV).is_file()
    assert (out / sb.BATCH_DONOR_TSV).is_file()
    assert (out / sb.BATCH_CONTRAST_TSV).is_file()
    assert (out / sb.BATCH_README).is_file()
    summary = result["summary"]
    assert summary["format"] == sb.BATCH_SUMMARY_FORMAT
    assert summary["counts"]["denominators"]["matched_pair_count"] == 440
    assert summary["counts"]["denominators"]["donor_panel_pair_count"] == 132
    assert summary["counts"]["denominators"]["density_pair_count"] == 176
    assert summary["counts"]["denominators"]["fixed_parameter_pair_count"] == 132
    assert summary["counts"]["denominators"]["donor_share_row_count"] == 12276
    assert summary["counts"]["denominators"]["native_donor_share_row_count"] == 6204
    assert summary["counts"]["denominators"]["common23_donor_share_row_count"] == 6072
    assert summary["batch_script"] == sb._batch_script_entry()
    assert summary["first_probe"]["readback_output_count"] == 11
    assert summary["counts"]["observed"]["conditions"] == 264
    assert summary["counts"]["observed"]["target_conditions_pass"] == 66
    assert summary["counts"]["observed"]["native_vectors_valid"] == 264
    assert summary["counts"]["observed"]["common23_vectors_valid"] == 264
    assert summary["counts"]["observed"]["top1_summaries"] == 528
    assert summary["counts"]["observed"]["top3_summaries"] == 528
    assert summary["counts"]["observed"]["abd0339_mass_reported"] == 132
    assert summary["counts"]["observed"]["native_donor_share_rows"] == 6204
    assert summary["counts"]["observed"]["common23_donor_share_rows"] == 6072
    assert summary["counts"]["observed"]["donor_share_rows"] == 12276
    assert summary["counts"]["observed"]["donor_panel_pairs"] == 132
    assert summary["counts"]["observed"]["density_pairs"] == 176
    assert summary["counts"]["observed"]["parameter_pairs"] == 132
    assert summary["counts"]["observed"]["matched_pairs_eligible"] == 440
    assert summary["windows_pooled"] is False
    assert summary["parameter_selection"] is False
    assert summary["first_probe"]["read_only"] is True
    assert summary["first_probe"]["rerun"] is False
    assert summary["first_probe"]["readback_output_count"] == 11
    batch_statuses = sorted((out / "probes").glob("*/status.json"))
    assert len(batch_statuses) == 23
    for status_path in batch_statuses:
        status = json.loads(status_path.read_text())
        assert status["batch_script_sha256"] == sb._batch_script_entry()["sha256"]
    assert len(summary["combination_ids"]) == 24
    assert len(summary["per_run_status_sha256"]) == 24
    assert len(list((out / sb.BATCH_VECTOR_TSV).read_text().splitlines())) == 529
    assert len(list((out / sb.BATCH_DONOR_TSV).read_text().splitlines())) == 12277
    assert len(list((out / sb.BATCH_CONTRAST_TSV).read_text().splitlines())) == 441
    batch_manifest = json.loads((out / sb.BATCH_MANIFEST_NAME).read_text())
    assert batch_manifest["batch_script"] == sb._batch_script_entry()
    tampered_status = json.loads(batch_statuses[0].read_text())
    tampered_status["batch_script_sha256"] = "0" * 64
    with pytest.raises(sb.Refusal, match="batch-script hash"):
        sb._verify_batch_status(
            tampered_status,
            batch_manifest["commands"][0],
            batch_manifest,
            summary["batch_manifest"]["sha256"],
        )
    assert sb.si.sha256_file(ready["pilot_root"] / "manifest.json") == old_manifest_sha
    assert sb.si.sha256_file(Path(ready["first"]["status_path"])) == old_status_sha
    assert sorted(path.name for path in (ready["pilot_root"] / "probes").iterdir()) == [
        Path(ready["first"]["probe_dir"]).name
    ]


def test_mock_batch_stops_on_first_failure(ready, monkeypatch):
    _patch_constants(monkeypatch, ready)
    out = ready["run_root"] / "batch_mock_failure"
    old_manifest_sha = sb.si.sha256_file(ready["pilot_root"] / "manifest.json")
    _FakePopen.calls.clear()
    monkeypatch.setattr(sb.subprocess, "Popen", _MissingEM)
    monkeypatch.setattr(sb.os, "readlink", lambda path: _FakePopen.last_cwd)
    with pytest.raises(sb.Refusal, match="EMprobs"):
        sb.run_remaining(
            out,
            execute=True,
            pilot_root=ready["pilot_root"],
            run_root=ready["run_root"],
        )
    assert len(_FakePopen.calls) == 1
    probes = sorted((out / "probes").iterdir())
    assert len(probes) == 1
    status = json.loads((probes[0] / "status.json").read_text())
    assert status["status"] == "FAILED"
    assert status["cp_invoked"] is True
    assert isinstance(status["error"], str)
    assert not (out / sb.BATCH_SUMMARY_NAME).exists()
    assert sb.si.sha256_file(ready["pilot_root"] / "manifest.json") == old_manifest_sha


def test_mock_batch_rejects_existing_root(ready, monkeypatch):
    _patch_constants(monkeypatch, ready)
    out = ready["run_root"] / "batch_existing"
    out.mkdir(mode=0o700)
    os.chmod(out, 0o700)
    with pytest.raises(FileExistsError):
        sb.run_remaining(
            out,
            execute=False,
            pilot_root=ready["pilot_root"],
            run_root=ready["run_root"],
        )


def test_fresh_root_rejects_symlink(ready, monkeypatch):
    _patch_constants(monkeypatch, ready)
    target = ready["run_root"] / "batch_symlink_target"
    target.mkdir(mode=0o700)
    out = ready["run_root"] / "batch_symlink"
    out.symlink_to(target)
    with pytest.raises((ValueError, sb.Refusal, OSError)):
        sb.run_remaining(
            out,
            execute=False,
            pilot_root=ready["pilot_root"],
            run_root=ready["run_root"],
        )
    assert target.is_dir() and not target.joinpath("manifest.json").exists()


def test_target_callability_threshold_uses_observed_count(tmp_path):
    pilot_root = tmp_path / "pilot"
    path = pilot_root / "inputs" / "chr1A" / "full" / "lr24.callability.tsv"
    path.parent.mkdir(parents=True)
    rows = ["sample\tobserved\ttotal\teligible"]
    for index, recipient in enumerate(sp.EXPECTED_RECIPIENTS):
        observed, total = (10, 21) if index == 0 else (10, 20)
        eligible = "true" if observed * 2 >= total else "false"
        rows.append(f"{recipient}\t{observed}\t{total}\t{eligible}")
    path.write_text("\n".join(rows) + "\n")
    result = sb._callability(pilot_root, "chr1A", "full", "lr24")
    assert result[sp.EXPECTED_RECIPIENTS[0]] is False
    assert all(result[recipient] is True for recipient in sp.EXPECTED_RECIPIENTS[1:])
    rows[1] = rows[1].replace("\tfalse", "\ttrue")
    path.write_text("\n".join(rows) + "\n")
    with pytest.raises(sb.Refusal, match="eligibility flag"):
        sb._callability(pilot_root, "chr1A", "full", "lr24")


def test_normalization_keeps_abstention_without_fill():
    base = {"a": 1.0, "b": 1.0}
    missing = sb._normalize({"a": 1.0}, ["a", "b"])
    assert missing["status"] == "ABSTAINED"
    assert "MISSING_DONOR:b" in missing["reasons"]
    assert "b" not in missing["shares"]
    none_missing = sb._normalize({"a": None, "b": 1.0}, ["a", "b"])
    assert none_missing["status"] == "ABSTAINED"
    assert none_missing["reasons"] == ["MISSING_DONOR:a"]
    zero = sb._normalize({"a": 0.0, "b": 0.0}, ["a", "b"])
    assert zero["status"] == "ABSTAINED"
    assert zero["total"] is None
    nonfinite = sb._normalize({"a": float("nan"), "b": 1.0}, ["a", "b"])
    assert nonfinite["status"] == "ABSTAINED"
    with pytest.raises(sb.Refusal, match="negative"):
        sb._normalize({"a": -0.1, "b": 1.0}, ["a", "b"])
    ok = sb._normalize(base, ["a", "b"])
    assert ok["status"] == "OK"
    assert ok["total"] == 2.0
    assert ok["shares"] == {"a": 0.5, "b": 0.5}


def test_chunkcounts_parse_retains_row_level_abstentions_and_refuses_hard_errors():
    donors = list(sp.EXPECTED_LR24_DONORS)
    recipients = list(sp.EXPECTED_RECIPIENTS)
    rows = [["1.000000"] * len(donors) for _ in recipients]
    rows[1][3] = ""
    rows[2][1] = "nan"
    rows[3] = ["0.000000"] * len(donors)
    rows[5][2] = "NA"
    chunk = sb._chunkcounts(
        _chunkcounts_rows_text(donors, recipients, rows), donors, recipients
    )
    assert chunk["shape"] == [len(recipients), len(donors)]
    assert chunk["row_status"][0] == "OK"
    assert chunk["row_status"][1] == "ABSTAINED"
    assert chunk["rows"][1]["reasons"] == ["MISSING_DONOR:JZ145"]
    assert chunk["rows"][1]["values"]["JZ145"] is None
    assert chunk["rows"][1]["tokens"]["JZ145"] == ""
    assert chunk["row_sums"][1] is None
    assert chunk["row_status"][2] == "ABSTAINED"
    assert chunk["rows"][2]["reasons"] == ["NONFINITE_VALUE:ABD_0058"]
    assert chunk["rows"][2]["states"]["ABD_0058"] == "NONFINITE"
    assert chunk["row_status"][3] == "ABSTAINED"
    assert chunk["rows"][3]["reasons"] == ["ROW_SUM_NOT_POSITIVE"]
    assert chunk["row_sums"][3] == 0.0
    assert chunk["row_status"][5] == "ABSTAINED"
    assert chunk["rows"][5]["reasons"] == ["MISSING_DONOR:ABD_0085_0219_P1845A"]
    assert chunk["rows"][5]["values"]["ABD_0085_0219_P1845A"] is None
    assert chunk["rows"][5]["tokens"]["ABD_0085_0219_P1845A"] == "NA"
    assert chunk["zero_row_sum_count"] == 1
    assert chunk["missing_value_count"] == 2
    assert chunk["nonfinite_value_count"] == 1

    negative_rows = [["1.000000"] * len(donors) for _ in recipients]
    negative_rows[0][-1] = "-0.100000"
    with pytest.raises(sb.Refusal, match="negative"):
        sb._chunkcounts(
            _chunkcounts_rows_text(donors, recipients, negative_rows),
            donors,
            recipients,
        )

    swapped = list(donors)
    swapped[0], swapped[1] = swapped[1], swapped[0]
    with pytest.raises(sb.Refusal, match="donor order"):
        sb._chunkcounts(
            _chunkcounts_rows_text(swapped, recipients, rows), donors, recipients
        )
    reordered_recipients = [recipients[1], recipients[0], *recipients[2:]]
    with pytest.raises(sb.Refusal, match="recipient order"):
        sb._chunkcounts(
            _chunkcounts_rows_text(donors, recipients, rows),
            donors,
            reordered_recipients,
        )
    short_rows = [["1.000000"] * len(donors) for _ in recipients]
    short_rows[0] = short_rows[0][:-1]
    with pytest.raises(sb.Refusal, match="row width"):
        sb._chunkcounts(
            _chunkcounts_rows_text(donors, recipients, short_rows),
            donors,
            recipients,
        )


def test_parsed_rows_abstain_vectors_and_affected_pairs():
    donors = list(sp.EXPECTED_LR24_DONORS)
    recipients = list(sp.EXPECTED_RECIPIENTS)
    rows = [["1.000000"] * len(donors) for _ in recipients]
    rows[1][3] = ""
    rows[2][1] = "nan"
    rows[3] = ["0.000000"] * len(donors)
    chunk = sb._chunkcounts(
        _chunkcounts_rows_text(donors, recipients, rows), donors, recipients
    )
    command = _condition_command(donors)
    common = [donor for donor in donors if donor != sb.REMOVED_DONOR]
    valid = sb._condition(
        command, recipients[0], chunk["rows"][0], True, common, sb.REMOVED_DONOR
    )
    assert valid["native"]["status"] == "OK"
    assert valid["common23"]["status"] == "OK"
    expected_reasons = {
        1: "MISSING_DONOR:JZ145",
        2: "NONFINITE_VALUE:ABD_0058",
        3: "ROW_SUM_NOT_POSITIVE",
    }
    for row_index, expected_reason in expected_reasons.items():
        condition = sb._condition(
            command,
            recipients[row_index],
            chunk["rows"][row_index],
            True,
            common,
            sb.REMOVED_DONOR,
        )
        assert condition["native"]["status"] == "ABSTAINED"
        assert condition["common23"]["status"] == "ABSTAINED"
        assert expected_reason in condition["common23"]["reasons"]
        pair = sb._pair_record(
            f"pair-{row_index}",
            "donor_panel",
            "chr1A",
            valid,
            condition,
            "common23",
        )
        assert pair["status"] == "ABSTAINED"
        assert pair["tvd"] is None
        assert any(
            reason.startswith("second:") and expected_reason in reason
            for reason in pair["reasons"]
        )


def test_removed_donor_missing_keeps_common23_support_without_fill():
    donors = list(sp.EXPECTED_LR24_DONORS)
    recipients = list(sp.EXPECTED_RECIPIENTS)
    rows = [["1.000000"] * len(donors) for _ in recipients]
    rows[0][0] = ""
    chunk = sb._chunkcounts(
        _chunkcounts_rows_text(donors, recipients, rows), donors, recipients
    )
    command = _condition_command(donors)
    common = [donor for donor in donors if donor != sb.REMOVED_DONOR]
    condition = sb._condition(
        command, recipients[0], chunk["rows"][0], True, common, sb.REMOVED_DONOR
    )
    assert condition["native"]["status"] == "ABSTAINED"
    assert condition["native"]["reasons"] == ["MISSING_DONOR:ABD_0339"]
    assert condition["native"]["raw_counts"]["ABD_0339"] == ""
    assert condition["native"]["raw_states"]["ABD_0339"] == "MISSING"
    assert condition["common23"]["status"] == "OK"
    assert condition["common23"]["required_donor_count"] == 23
    assert sum(condition["common23"]["shares"].values()) == pytest.approx(1.0)
    assert "ABD_0339" not in condition["common23"]["shares"]


def test_donor_rows_complete_raw_shares_and_recompute_common23_tvd():
    donors = list(sp.EXPECTED_LR24_DONORS)
    recipients = list(sp.EXPECTED_RECIPIENTS)
    rows = [["1.000000"] * len(donors) for _ in recipients]
    rows[0] = [f"{1.0 + index * 0.01:.6f}" for index in range(len(donors))]
    rows[4] = [f"{2.0 + index * 0.02:.6f}" for index in range(len(donors))]
    rows[1][3] = ""
    rows[2][0] = ""
    chunk = sb._chunkcounts(
        _chunkcounts_rows_text(donors, recipients, rows), donors, recipients
    )
    command = _condition_command(donors)
    common = [donor for donor in donors if donor != sb.REMOVED_DONOR]
    conditions = [
        sb._condition(
            command,
            recipients[row_index],
            chunk["rows"][row_index],
            True,
            common,
            sb.REMOVED_DONOR,
        )
        for row_index in (0, 4, 1, 2)
    ]
    donor_rows = sb._donor_rows(conditions)
    assert len(donor_rows) == 4 * 47
    assert {(row["vector_kind"]) for row in donor_rows} == {"native", "common23"}
    for condition, recipient in zip(conditions, (recipients[0], recipients[4], recipients[1], recipients[2])):
        for kind in ("native", "common23"):
            vector_rows = [
                row
                for row in donor_rows
                if row["recipient"] == recipient and row["vector_kind"] == kind
            ]
            assert [row["donor_id"] for row in vector_rows] == (
                donors if kind == "native" else common
            )
            if condition[kind]["status"] == "OK":
                assert sum(float(row["normalized_share"]) for row in vector_rows) == pytest.approx(1.0)
                for row in vector_rows:
                    assert row["raw_state"] == "OK"
                    assert row["normalized_share"] != ""
            else:
                assert all(row["normalized_share"] == "" for row in vector_rows)
    missing_rows = [
        row
        for row in donor_rows
        if row["recipient"] == recipients[1] and row["vector_kind"] == "native"
    ]
    assert [row for row in missing_rows if row["donor_id"] == "JZ145"][0]["raw_state"] == "MISSING"
    assert [row for row in missing_rows if row["donor_id"] == "JZ145"][0]["raw_count"] == ""
    removed_rows = [
        row
        for row in donor_rows
        if row["recipient"] == recipients[2] and row["vector_kind"] == "common23"
    ]
    assert len(removed_rows) == 23
    assert sum(float(row["normalized_share"]) for row in removed_rows) == pytest.approx(1.0)
    valid_native_rows = [
        row
        for row in donor_rows
        if row["recipient"] == recipients[0] and row["vector_kind"] == "native"
    ]
    assert [row["raw_count"] for row in valid_native_rows] == rows[0]

    pair = sb._pair_record(
        "pair-tvd",
        "donor_panel",
        "chr1A",
        conditions[0],
        conditions[1],
        "common23",
    )
    assert pair["status"] == "OK"
    share_maps = {}
    for recipient in (recipients[0], recipients[4]):
        share_maps[recipient] = {
            row["donor_id"]: float(row["normalized_share"])
            for row in donor_rows
            if row["recipient"] == recipient and row["vector_kind"] == "common23"
        }
    assert sb._tvd(share_maps[recipients[0]], share_maps[recipients[4]]) == pair["tvd"]


def test_readback_output_hashes_and_path_scope_are_enforced(tmp_path):
    probe = tmp_path / "probe"
    probe.mkdir()
    (probe / "a.out").write_text("a")
    (probe / "b.out").write_text("bb")
    (probe / sb.FIRST_READBACK_NAME).write_text("{}")
    outputs = [
        {
            "name": path.name,
            "bytes": path.stat().st_size,
            "sha256": sb.si.sha256_file(path),
        }
        for path in sorted(probe.iterdir(), key=lambda item: item.name)
        if path.name != sb.FIRST_READBACK_NAME
    ]
    readback = {"outputs": outputs}
    verified = sb._verify_readback_output_files(readback, probe, sb.FIRST_READBACK_NAME)
    assert [item["name"] for item in verified] == ["a.out", "b.out"]

    (probe / "a.out").write_text("z")
    with pytest.raises(sb.Refusal, match="output hash changed"):
        sb._verify_readback_output_files(readback, probe, sb.FIRST_READBACK_NAME)
    (probe / "a.out").write_text("a")

    escaped = copy.deepcopy(readback)
    escaped["outputs"][0]["name"] = "../a.out"
    with pytest.raises(sb.Refusal, match="escapes the probe directory"):
        sb._verify_readback_output_files(escaped, probe, sb.FIRST_READBACK_NAME)

    (probe / "extra.out").write_text("extra")
    with pytest.raises(sb.Refusal, match="files differ"):
        sb._verify_readback_output_files(readback, probe, sb.FIRST_READBACK_NAME)


def test_batch_manifest_binds_script_hash_and_tamper_is_refused(ready, monkeypatch):
    _patch_constants(monkeypatch, ready)
    context = sb._load_source_context(ready["pilot_root"], ready["run_root"])
    out = ready["run_root"] / "batch_script_binding"
    commands = sb._build_batch_plan(context, out)
    manifest = sb._batch_manifest(context, commands, out)
    assert manifest["batch_script"] == sb._batch_script_entry()
    assert sb._verify_batch_manifest_script(manifest) == sb._batch_script_entry()
    tampered = copy.deepcopy(manifest)
    tampered["batch_script"]["sha256"] = "0" * 64
    with pytest.raises(sb.Refusal, match="batch-script SHA-256"):
        sb._verify_batch_manifest_script(tampered)


def test_top_ties_at_exact_tolerance_and_top3_cutoff():
    tied = sb._top_summary(
        {"a": 0.5, "b": 0.5 - 1e-12, "c": 0.0},
        ["a", "b", "c"],
    )
    assert tied["top1"]["tied"] is True
    assert tied["top1"]["donor_ids"] == ["a", "b"]
    assert tied["top1_margin"] == 0.0
    not_tied = sb._top_summary(
        {"a": 0.5, "b": 0.5 - 1e-9, "c": 0.0},
        ["a", "b", "c"],
    )
    assert not_tied["top1"]["tied"] is False
    assert not_tied["top1"]["donor_ids"] == ["a"]
    assert not_tied["top1_margin"] == pytest.approx(1e-9, abs=1e-15)
    boundary = sb._top_summary(
        {"a": 0.25, "b": 0.2, "c": 0.2, "d": 0.2 - 5e-13, "e": 0.15},
        ["a", "b", "c", "d", "e"],
    )
    assert boundary["top3"]["donor_ids"] == ["a", "b", "c", "d"]
    assert boundary["top3"]["tied"] is True


def test_tvd_boundaries_pair_abstention_and_pair_denominators():
    assert sb._tvd({"a": 0.5, "b": 0.5}, {"a": 0.5, "b": 0.5}) == 0.0
    assert sb._tvd({"a": 1.0, "b": 0.0}, {"a": 0.0, "b": 1.0}) == 1.0
    assert sb._tvd({"a": 0.75, "b": 0.25}, {"a": 0.25, "b": 0.75}) == pytest.approx(0.5)
    with pytest.raises(sb.Refusal, match="same donor support"):
        sb._tvd({"a": 1.0}, {"a": 0.5, "b": 0.5})
    expected = sb._expected_counts()
    assert expected["donor_panel_pair_count"] == 132
    assert expected["density_pair_count"] == 176
    assert expected["fixed_parameter_pair_count"] == 132
    assert expected["matched_pair_count"] == 440
    first_vector = {
        "status": "ABSTAINED",
        "reasons": ["ROW_SUM_NOT_POSITIVE"],
        "shares": {},
    }
    condition = {
        "panel": "lr24",
        "density": "full",
        "ne_text": "100",
        "mu_text": "0.01",
        "recipient": "r",
        "combination_id": "c",
        "target_coverage_eligible": True,
        "native": first_vector,
    }
    pair = sb._pair_record("p", "donor_panel", "chr1A", condition, condition, "native")
    assert pair["status"] == "ABSTAINED"
    assert pair["tvd"] is None
    assert pair["reasons"] == [
        "first:ROW_SUM_NOT_POSITIVE",
        "second:ROW_SUM_NOT_POSITIVE",
    ]


def test_batch_plan_relocates_only_output_and_rejects_duplicate_commands(ready, monkeypatch):
    _patch_constants(monkeypatch, ready)
    context = sb._load_source_context(ready["pilot_root"], ready["run_root"])
    out = ready["run_root"] / "batch_plan_only"
    commands = sb._build_batch_plan(context, out)
    assert len(commands) == 23
    for command in commands:
        assert command["argv"][23] == "-o"
        assert command["argv"][24] == command["prefix"]
        assert command["same_except_output_prefix"] is True
        assert command["combination_id"] != sp.FIRST_COMBINATION_ID
    duplicate = copy.deepcopy(context)
    duplicate["commands"][2] = duplicate["commands"][1]
    with pytest.raises(sb.Refusal, match="duplicate"):
        sb._build_batch_plan(duplicate, out)


def test_real_source_argv_hashes_and_first_probe_fixed(ready, monkeypatch):
    _patch_constants(monkeypatch, ready)
    context = sb._load_source_context(ready["pilot_root"], ready["run_root"])
    assert len(context["commands"]) == 24
    assert context["first_command"]["combination_id"] == sp.FIRST_COMBINATION_ID
    assert context["first_probe"]["status_sha256"] == ready["status_sha"]
    assert context["first_probe"]["chunkcounts_sha256"] == ready["chunk_sha"]
    assert context["first_probe"]["emprobs_sha256"] == ready["em_sha"]
    assert context["first_probe"]["readback_sha256"] == ready["readback_sha"]
    for command in context["commands"]:
        assert sb._argv_hash(command["argv"]) == command["argv_sha256"]
        assert sb._argv_hash(command["time_argv"]) == command["time_argv_sha256"]
