"""Tests for the R84 stability-pilot builder, verifier, and probe interface."""

from __future__ import annotations

import json
import os
import signal
import subprocess
import sys
from pathlib import Path

import pytest

sys.path.insert(0, str(Path(__file__).resolve().parent))

import stability_inputs as si
import stability_pilot as sp


def _chunkcounts(donors, recipients, *, reverse_donors=False, reverse_recipients=False):
    donor_order = list(reversed(donors)) if reverse_donors else list(donors)
    recipient_order = (
        list(reversed(recipients)) if reverse_recipients else list(recipients)
    )
    lines = ["Recipient\t" + "\t".join(donor_order)]
    for row_index, recipient in enumerate(recipient_order):
        values = [str((row_index + 1) * 100 + i) for i in range(len(donors))]
        lines.append(recipient + "\t" + "\t".join(values))
    return "\n".join(lines) + "\n"


def _resources() -> str:
    return "\n".join(
        [
            'Command being timed: "cp -j -f config 0 0 -i 0 -n 100 -M 0.01 -s 0 -S 20261219 -g phase -t ids -r rec -o prefix"',
            "User time (seconds): 10.50",
            "System time (seconds): 0.25",
            "Percent of CPU this job got: 99%",
            "Elapsed (wall clock) time (h:mm:ss or m:ss): 0:10.86",
            "Maximum resident set size (kbytes): 524288",
            "Exit status: 0",
        ]
    ) + "\n"


@pytest.fixture(scope="module")
def built(tmp_path_factory):
    run_root = tmp_path_factory.mktemp("pilot_run")
    os.chmod(run_root, 0o700)
    audits = run_root / "audit_v3"
    audits.mkdir(mode=0o700)
    os.chmod(audits, 0o700)
    pilot_root = run_root / "pilot_v1"
    payload = sp.build_pilot(pilot_root, run_root)
    return run_root, pilot_root, payload


def test_build_check_manifest_and_command_contract(built):
    run_root, pilot_root, payload = built
    manifest_path = pilot_root / "manifest.json"
    manifest = json.loads(manifest_path.read_text())
    assert manifest["no_cp_invoked"] is True
    assert manifest["status"] == "INPUTS_READY; no ChromoPainter calls"
    assert manifest["conditions"] == payload["counts"]
    assert manifest["conditions"]["unique_target_condition_count"] == 66
    assert manifest["conditions"]["panel_condition_count"] == 132
    assert manifest["conditions"]["density_pair_count"] == 44
    assert manifest["conditions"]["all_matched_pairs_pass"] is True
    assert len(payload["files"]) == 55
    assert len(payload["commands"]) == 24
    assert manifest["first_probe"]["executed"] is False
    assert not (pilot_root / "probes").exists()
    assert sp.check_pilot(pilot_root, run_root)["manifest_sha256"] == payload[
        "manifest_sha256"
    ]
    assert si.sha256_file(manifest_path) == payload["manifest_sha256"]
    assert manifest["commands"]["cp_argv_length"] == 25
    assert manifest["commands"]["no_adaptive_flag"] is True
    assert manifest["commands"]["auto_expansion"] is False
    assert manifest["commands"]["authorized_combination_ids"] == [sp.FIRST_COMBINATION_ID]
    assert manifest["commands"]["count"] == 24
    assert manifest["commands"]["order"][0] == sp.FIRST_COMBINATION_ID
    for command in payload["commands"]:
        assert len(command["argv"]) == 25
        assert "-a" not in command["argv"]
        assert command["argv"][0] == str(sp.CP_BIN)
        assert command["argv"][1:9] == ["cp", "-j", "-f", command["config_path"], "0", "0", "-i", "0"]
        assert command["argv"][12] == command["mu_text"]
        assert command["argv"][18] == command["phase_path"]
        assert command["argv"][20] == command["ids_path"]
        assert command["argv"][22] == command["rec_path"]
        assert command["argv"][24] == command["prefix"]
        assert len(command["time_argv"]) == 27
        assert command["time_argv"][:3] == ["/usr/bin/time", "-v", str(sp.CP_BIN)]
        assert command["command"].startswith("/usr/bin/time -v ")


def test_commands_cover_frozen_grid_and_share_rec(built):
    _, _, payload = built
    commands = payload["commands"]
    combinations = [command["combination_id"] for command in commands]
    assert len(combinations) == len(set(combinations)) == 24
    expected = {
        f"{chrom}:{panel}:{density}:{ne}:{mu}"
        for chrom in sp.WINDOW_SPECS
        for panel in sp.PANELS
        for density in sp.DENSITIES
        for ne, mu in (("100", "0.01"), ("1000", "0.001"))
    }
    assert set(combinations) == expected
    for group in {(c["window"], c["density"]) for c in commands}:
        members = [c for c in commands if (c["window"], c["density"]) == group]
        assert len(members) == 4
        assert len({c["rec_path"] for c in members}) == 1
        assert len({c["rec_sha256"] for c in members}) == 1
        assert {c["panel"] for c in members} == set(sp.PANELS)
        assert {c["donor_count"] for c in members} == {23, 24}
    for command in commands:
        donor_count = 24 if command["panel"] == "lr24" else 23
        assert command["donor_count"] == donor_count
        assert command["recipient_count"] == 11
        assert command["donors"] == (
            sp.EXPECTED_LR24_DONORS
            if command["panel"] == "lr24"
            else [d for d in sp.EXPECTED_LR24_DONORS if d != "ABD_0339"]
        )
        assert command["recipients"] == sp.EXPECTED_RECIPIENTS
    first = commands[0]
    assert first["combination_id"] == sp.FIRST_COMBINATION_ID
    assert first["window"] == "chr1A"
    assert first["panel"] == "lr24"
    assert first["density"] == "full"
    assert first["ne"] == 100.0
    assert first["mu"] == 0.01
    assert first["argv_sha256"] == payload["manifest"]["first_probe"]["argv_sha256"]
    assert payload["manifest"]["first_probe"]["expected_chunkcounts_shape"] == [11, 24]


def test_callability_files_are_role_specific_and_pass(built):
    _, pilot_root, payload = built
    for (chrom, density), expected in sp.EXPECTED_CALLABILITY.items():
        denominator = payload["manifest"]["window_density"][f"{chrom}/{density}"][
            "shared_markers"
        ]
        for panel in sp.PANELS:
            path = pilot_root / f"inputs/{chrom}/{density}/{panel}.callability.tsv"
            rows = [line.split("\t") for line in path.read_text().splitlines()]
            assert rows[0] == ["sample", "observed", "total", "eligible"]
            assert len(rows) == 12
            assert [row[0] for row in rows[1:]] == sp.EXPECTED_RECIPIENTS
            assert [int(row[1]) for row in rows[1:]] == list(expected)
            assert all(row[2] == str(denominator) for row in rows[1:])
            assert all(row[3] == "true" for row in rows[1:])
            assert all(2 * int(row[1]) >= int(row[2]) for row in rows[1:])
    for chrom, density in sp.EXPECTED_CALLABILITY:
        a = (pilot_root / f"inputs/{chrom}/{density}/lr24.callability.tsv").read_text()
        b = (pilot_root / f"inputs/{chrom}/{density}/lr23_transfer.callability.tsv").read_text()
        assert a == b
    for key, section in payload["manifest"]["window_density"].items():
        chrom, density = key.split("/")
        assert section["shared_markers"] == len(
            [line for line in (pilot_root / section["rec_path"]).read_text().splitlines()[1:]]
        )
        assert section["rec_sha256"] == si.sha256_file(pilot_root / section["rec_path"])
        for panel in sp.PANELS:
            assert section["panels"][panel]["phase_sha256"] == si.sha256_file(
                pilot_root / section["panels"][panel]["phase_path"]
            )


def test_check_detects_modified_generated_input(tmp_path):
    run_root = tmp_path / "run"
    run_root.mkdir(mode=0o700)
    os.chmod(run_root, 0o700)
    audit = run_root / "audit_v3"
    audit.mkdir(mode=0o700)
    os.chmod(audit, 0o700)
    pilot_root = run_root / "pilot_v1"
    sp.build_pilot(pilot_root, run_root)
    target = pilot_root / "inputs/chr1A/full/lr24.donors"
    target.write_text(target.read_text() + "EXTRA\n")
    with pytest.raises(sp.Refusal, match="reconstructed|SHA-256|differs"):
        sp.check_pilot(pilot_root, run_root)


def test_build_refuses_existing_root_and_symlink(built, tmp_path):
    run_root, pilot_root, _ = built
    with pytest.raises(FileExistsError):
        sp.build_pilot(pilot_root, run_root)
    other = tmp_path / "other_run"
    other.mkdir(mode=0o700)
    audit = other / "audit_v3"
    audit.mkdir(mode=0o700)
    target = tmp_path / "target"
    target.mkdir()
    (other / "pilot_v1").symlink_to(target, target_is_directory=True)
    with pytest.raises(ValueError):
        sp.build_pilot(other / "pilot_v1", other)
    with pytest.raises(sp.Refusal):
        sp.build_pilot(other / "wrong", other)


def test_strict_chunkcounts_requires_exact_order_and_positive_rows():
    donors = list(sp.EXPECTED_LR24_DONORS)
    recipients = list(sp.EXPECTED_RECIPIENTS)
    text = _chunkcounts(donors, recipients)
    parsed = sp._strict_chunkcounts(text, donors, recipients)
    assert parsed["shape"] == [11, 24]
    assert parsed["header"] == ["Recipient", *donors]
    assert len(parsed["row_sums"]) == 11
    assert all(sum_value > 0.0 for sum_value in parsed["row_sums"])
    with pytest.raises(sp.Refusal, match="donor order"):
        sp._strict_chunkcounts(
            _chunkcounts(donors, recipients, reverse_donors=True), donors, recipients
        )
    with pytest.raises(sp.Refusal, match="recipient order"):
        sp._strict_chunkcounts(
            _chunkcounts(donors, recipients, reverse_recipients=True), donors, recipients
        )
    rows = text.splitlines()
    negative = "\n".join(
        [rows[0], rows[1].replace(rows[1].split("\t")[1], "-1", 1), *rows[2:]]
    ) + "\n"
    with pytest.raises(sp.Refusal, match="invalid"):
        sp._strict_chunkcounts(negative, donors, recipients)
    zero = "\n".join(
        [rows[0], rows[1].split("\t")[0] + "\t" + "\t".join("0" for _ in donors), *rows[2:]]
    ) + "\n"
    with pytest.raises(sp.Refusal, match="row sum"):
        sp._strict_chunkcounts(zero, donors, recipients)
    nan = "\n".join(
        [rows[0], rows[1].replace(rows[1].split("\t")[1], "nan", 1), *rows[2:]]
    ) + "\n"
    with pytest.raises(sp.Refusal, match="invalid"):
        sp._strict_chunkcounts(nan, donors, recipients)
    with pytest.raises(sp.Refusal, match="row count"):
        sp._strict_chunkcounts(text + "extra\t" + "\t".join("1" for _ in donors) + "\n", donors, recipients)


def test_subset_phase_and_callability_gate():
    source = si.Phase(
        n_ind=3,
        positions=(10, 20, 30),
        haplotypes=("010", "991", "111"),
    )
    subset = sp._subset_phase(
        source, ["d1", "d2", "r1"], (10, 30), ["r1", "d1", "d2"]
    )
    assert subset.n_ind == 3
    assert subset.positions == (10, 30)
    assert subset.haplotypes == ("11", "00", "91")
    with pytest.raises(ValueError):
        si.validate_phase_codes(
            subset,
            ["r1", "d1", "d2"],
            ["d1", "d2"],
            ["r1"],
            label="test",
        )
    phase = si.Phase(n_ind=1, positions=(1, 2, 3, 4), haplotypes=("9999",))
    markers = [si.Marker("chr1A", p, f"m{p}", "A", "C") for p in phase.positions]
    with pytest.raises(sp.Refusal, match="below 50"):
        sp._callability_text(
            phase,
            ["r1"],
            markers,
            ["r1"],
            [0],
            label="test",
        )


def test_rec_formula_and_gate_contract():
    map_positions = (0, 1000)
    map_cms = (0.0, 5.0)
    markers = [
        si.Marker("chr1A", 10 + 10 * i, f"m{i}", "A", "C")
        for i in range(100)
    ]
    text, rec, gate, metrics = sp._build_rec(markers, map_positions, map_cms)
    assert text.startswith("start.pos\trecom.rate.perbp\n")
    assert text.splitlines()[-1] == "1000\t0"
    assert rec.rates[-1] == 0.0
    assert len(rec.rates) == len(markers)
    assert metrics["cp_floor_intervals"] == 0
    assert metrics["cp_floor_added_cm"] == 0.0
    assert float(text.splitlines()[1].split("\t")[1]) == pytest.approx(5e-5, rel=1e-15)
    assert gate.gate is True


def test_resource_parser_requires_gnu_time_metrics():
    parsed = sp._parse_resources(_resources())
    assert parsed["user_seconds"] == 10.5
    assert parsed["system_seconds"] == 0.25
    assert parsed["cpu_seconds"] == 10.75
    assert parsed["percent_cpu"] == 99
    assert parsed["elapsed_seconds"] == 10.86
    assert parsed["max_rss_kbytes"] == 524288
    assert parsed["exit_status"] == 0
    with pytest.raises(sp.Refusal, match="missing"):
        sp._parse_resources("User time (seconds): 1.0\n")


def test_first_selection_dry_run_and_no_auto_expansion(built, monkeypatch, capsys):
    _, pilot_root, payload = built
    with pytest.raises(sp.Refusal, match="explicitly selected"):
        sp._select_first_command(payload, "chr1A:lr24:odd:100:0.01")
    monkeypatch.setattr(sp, "check_pilot", lambda *args, **kwargs: payload)
    code = sp.main(["run-first", "--combination", sp.FIRST_COMBINATION_ID])
    assert code == 0
    output = json.loads(capsys.readouterr().out)
    assert output["executed"] is False
    assert output["cp_invoked"] is False
    assert output["combination_id"] == sp.FIRST_COMBINATION_ID
    assert output["authorized_combination_ids"] == [sp.FIRST_COMBINATION_ID]
    assert output["auto_expansion"] is False
    assert output["remaining_combinations_not_run"] == 23
    assert not (pilot_root / "probes").exists()
    code = sp.main(["run-first", "--combination", "chr1D:lr24:full:100:0.01"])
    assert code == 2
    assert "explicitly selected" in capsys.readouterr().err


def test_no_symlink_source_or_existing_output(tmp_path):
    target = tmp_path / "target"
    target.write_text("data")
    link = tmp_path / "link"
    link.symlink_to(target)
    with pytest.raises(ValueError):
        sp._source_entry(link, None, "test")
    text_path = tmp_path / "text"
    sp._write_exclusive(text_path, "old\n")
    with pytest.raises(FileExistsError):
        sp._write_exclusive(text_path, "new\n")
    assert text_path.read_text() == "old\n"


def _probe_stdout(command):
    lines = ["Running in cp mode", *command["argv"][1:]]
    lines.extend(
        [
            f"  num donor pops = {command['donor_count']}",
            f"  Using individuals [1 - {command['recipient_count']}] as recipients",
            "  Number of EM-runs = 0",
            "ChromoPainter completed successfully.",
            f"  N_e value = {command['ne']:.6f}",
            f"  Global mutation value = {command['mu']:.6f}",
        ]
    )
    return "\n".join(lines) + "\n"


def _probe_resources(command, *, exit_status=0, omit=()):
    lines = [f'Command being timed: "{" ".join(command["argv"])}"']
    if "user_time" not in omit:
        lines.append("User time (seconds): 10.50")
    if "system_time" not in omit:
        lines.append("System time (seconds): 0.25")
    lines.append("Percent of CPU this job got: 99%")
    lines.append("Elapsed (wall clock) time (h:mm:ss or m:ss): 0:10.86")
    if "max_rss" not in omit:
        lines.append("Maximum resident set size (kbytes): 524288")
    lines.append(f"Exit status: {exit_status}")
    return "\n".join(lines) + "\n"


@pytest.fixture
def fresh_pilot(tmp_path):
    run_root = tmp_path / "run"
    run_root.mkdir(mode=0o700)
    os.chmod(run_root, 0o700)
    audit = run_root / "audit_v3"
    audit.mkdir(mode=0o700)
    os.chmod(audit, 0o700)
    return sp.build_pilot(run_root / "pilot_v1", run_root)


def _install_fake_probe(
    monkeypatch,
    command,
    *,
    returncode=0,
    resource_exit=0,
    resource_omit=(),
    write_chunkcounts=True,
    chunkcounts_text=None,
    write_emprobs=True,
    wait_for_signal=False,
    honor_term=True,
):
    calls = []
    signals = []
    instances = []

    class FakePopen:
        def __init__(self, args, stdout, stderr, **kwargs):
            calls.append((list(args), kwargs))
            self.pid = 999999
            self.args = list(args)
            self.returncode = None
            instances.append(self)
            os.write(stdout, _probe_stdout(command).encode())
            os.write(
                stderr,
                _probe_resources(
                    command, exit_status=resource_exit, omit=resource_omit
                ).encode(),
            )
            if write_chunkcounts:
                path = Path(command["chunkcounts_path"])
                path.write_text(
                    chunkcounts_text
                    or _chunkcounts(command["donors"], command["recipients"])
                )
                os.chmod(path, 0o600)
            if write_emprobs:
                path = Path(command["emprob_path"])
                path.write_text("this is not EMPAR output\n")
                os.chmod(path, 0o600)
            if not wait_for_signal:
                self.returncode = returncode

        def wait(self, timeout=None):
            if self.returncode is None:
                raise subprocess.TimeoutExpired(self.args, timeout)
            return self.returncode

        def poll(self):
            return self.returncode

        def signal(self, sig):
            if sig == signal.SIGKILL or (sig == signal.SIGTERM and honor_term):
                self.returncode = -int(sig)

    def killpg(pgid, sig):
        signals.append(sig)
        instances[-1].signal(sig)

    monkeypatch.setattr(sp.subprocess, "Popen", FakePopen)
    monkeypatch.setattr(sp.os, "killpg", killpg)
    monkeypatch.setattr(
        sp.os, "readlink", lambda path: str(command["probe_dir"])
    )
    return {"calls": calls, "signals": signals, "instances": instances}


def test_execute_first_complete_without_formal_emprob_check(
    fresh_pilot, monkeypatch
):
    # The probe is a resource diagnostic. Formal EMPAR validation and hashing
    # remain an external post-probe check using official._parse_emprob.
    payload = fresh_pilot
    command = payload["commands"][0]
    emprob_calls = []
    monkeypatch.setattr(
        sp.official,
        "_parse_emprob",
        lambda *args, **kwargs: emprob_calls.append((args, kwargs)),
    )
    state = _install_fake_probe(monkeypatch, command)
    status = sp._execute_first(payload, command)
    assert emprob_calls == []
    assert status["status"] == "COMPLETE"
    assert status["exit"] == 0
    assert status["resources"]["exit_status"] == 0
    assert status["chunkcounts"]["shape"] == [11, 24]
    assert not any("emprob" in key.lower() for key in status)
    assert Path(command["emprob_path"]).read_text() == "this is not EMPAR output\n"
    assert state["signals"] == []
    args, kwargs = state["calls"][0]
    assert args == [str(sp.TIME_BIN), "-v", *command["argv"]]
    assert kwargs["cwd"] == str(Path(command["probe_dir"]))
    assert kwargs["start_new_session"] is True
    assert kwargs["preexec_fn"] is sp._single_core_limit


def test_execute_first_fails_on_nonzero_process_exit(fresh_pilot, monkeypatch):
    payload = fresh_pilot
    command = payload["commands"][0]
    # Keep the log consistent with a completed CP run so that the actual
    # nonzero process return code is the branch that fails the probe.
    state = _install_fake_probe(
        monkeypatch, command, returncode=1, resource_exit=0
    )
    with pytest.raises(sp.Refusal, match=r"CP exited with status 1"):
        sp._execute_first(payload, command)
    status = json.loads(Path(command["status_path"]).read_text())
    assert status["status"] == "FAILED"
    assert status["exit"] == 1
    assert status["error"] == "CP exited with status 1"
    assert status["resources"]["exit_status"] == 0
    assert state["signals"] == []


@pytest.mark.parametrize(
    ("honor_term", "expected_signals", "expected_exit"),
    [
        (True, [signal.SIGTERM], -15),
        (False, [signal.SIGTERM, signal.SIGKILL], -9),
    ],
    ids=["term", "kill"],
)
def test_execute_first_timeout_stops_mocked_process_group(
    fresh_pilot,
    monkeypatch,
    honor_term,
    expected_signals,
    expected_exit,
):
    payload = fresh_pilot
    command = payload["commands"][0]
    monkeypatch.setattr(sp.official, "JOB_TIMEOUT_SECONDS", 0.01)
    state = _install_fake_probe(
        monkeypatch,
        command,
        wait_for_signal=True,
        honor_term=honor_term,
    )
    with pytest.raises(sp.Refusal, match=r"probe timeout after 0\.01s"):
        sp._execute_first(payload, command)
    status = json.loads(Path(command["status_path"]).read_text())
    assert status["status"] == "FAILED"
    assert status["timed_out"] is True
    assert status["stop_reason"] == "probe timeout after 0.01s"
    assert status["exit"] == expected_exit
    assert state["signals"] == expected_signals


def test_execute_first_fails_when_gnu_time_resource_missing(
    fresh_pilot, monkeypatch
):
    payload = fresh_pilot
    command = payload["commands"][0]
    state = _install_fake_probe(
        monkeypatch, command, resource_omit={"user_time"}
    )
    with pytest.raises(sp.Refusal, match="GNU time resource"):
        sp._execute_first(payload, command)
    status = json.loads(Path(command["status_path"]).read_text())
    assert status["status"] == "FAILED"
    assert "missing" in status["resource_error"]
    assert "GNU time resource exit status differs" in status["error"]
    assert state["signals"] == []


def test_execute_first_fails_when_chunkcounts_missing(fresh_pilot, monkeypatch):
    payload = fresh_pilot
    command = payload["commands"][0]
    state = _install_fake_probe(
        monkeypatch, command, write_chunkcounts=False
    )
    with pytest.raises(sp.Refusal, match="not a real regular file"):
        sp._execute_first(payload, command)
    status = json.loads(Path(command["status_path"]).read_text())
    assert status["status"] == "FAILED"
    assert status["error"].startswith("official chunkcounts is not")
    assert state["signals"] == []


def test_execute_first_fails_when_chunkcounts_are_wrong(fresh_pilot, monkeypatch):
    payload = fresh_pilot
    command = payload["commands"][0]
    wrong = _chunkcounts(
        command["donors"], command["recipients"], reverse_donors=True
    )
    state = _install_fake_probe(
        monkeypatch, command, chunkcounts_text=wrong
    )
    with pytest.raises(sp.Refusal, match="donor order"):
        sp._execute_first(payload, command)
    status = json.loads(Path(command["status_path"]).read_text())
    assert status["status"] == "FAILED"
    assert "donor order" in status["error"]
    assert state["signals"] == []


def test_execute_first_refuses_rerun_without_overwriting_status(
    fresh_pilot, monkeypatch
):
    payload = fresh_pilot
    command = payload["commands"][0]
    state = _install_fake_probe(monkeypatch, command)
    first = sp._execute_first(payload, command)
    assert first["status"] == "COMPLETE"
    status_path = Path(command["status_path"])
    before = status_path.read_text()
    with pytest.raises(FileExistsError):
        sp._execute_first(payload, command)
    assert status_path.read_text() == before
    assert len(state["calls"]) == 1
    assert state["signals"] == []
