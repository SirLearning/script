from io import StringIO
import os
from pathlib import Path
import stat as stat_module

import pytest

from scripts import sample_4dtv_cost as sampler


def stat_text(pid, comm, utime, stime, starttime, state="R", threads=4):
    fields = [state, 1, 1, 1, 0, 0, 0, 0, 0, 0, 0, utime, stime, 0, 0,
              20, 0, threads, 0, starttime, 0, 0]
    return f"{pid} ({comm}) " + " ".join(map(str, fields)) + "\n"


def write_proc(proc_root, pid, *, argv, utime, stime, starttime=100,
               threads=4, vmhwm=2048, comm="FastTreeMP"):
    proc = proc_root / str(pid)
    proc.mkdir(parents=True, exist_ok=True)
    (proc / "stat").write_text(stat_text(pid, comm, utime, stime, starttime,
                                         threads=threads))
    (proc / "status").write_text(
        f"Name:\t{comm}\nThreads:\t{threads}\nVmHWM:\t{vmhwm:8d} kB\n")
    (proc / "cmdline").write_bytes(
        b"\0".join(part.encode() for part in argv) + b"\0")
    return proc


def make_roots(tmp_path):
    fasttree = {
        "47": tmp_path / "47run_v4_fasttree_gradient",
        "48": tmp_path / "48run_v4_fasttree_full",
    }
    iqtree = {"54": tmp_path / "54run_v4_iqtree3_pilot"}
    for root in list(fasttree.values()) + list(iqtree.values()):
        root.mkdir()
    return fasttree, iqtree


def fasttree_argv(root, label="A.50000.r2"):
    output = root / "engine/tmp" / (
        f"{label}.20261220T010153Z-2328187-ae8958.nwk")
    return ["/data/home/tusr1/miniconda3/envs/popstruct/bin/FastTreeMP",
            "-nt", "-gtr", "-seed", "20261213", "-out", str(output)]


def iqtree_argv(prefix):
    return ["/data/home/tusr1/01projects/vmap4/22popstruct.genome/"
            "49run_v4_iqtree3_compare/software/iqtree3",
            "-s", "x.fa", "--prefix", str(prefix)]


def driver_argv(script):
    return ["/data/home/tusr1/miniconda3/envs/popstruct/bin/python",
            "-B", "-u", str(script), "--execute"]


def test_sampling_defaults_are_60s_and_10_days():
    assert sampler.INTERVAL_SECONDS == 60.0
    assert sampler.MAX_SECONDS == 10 * 24 * 60 * 60
    assert sampler.ALL_GONE_GRACE_SAMPLES == 3


def test_parse_stat_keeps_parentheses_and_manual_field_offsets():
    # Commands can contain spaces and ')' in /proc/<pid>/stat.
    raw = stat_text(1234, "FastTreeMP (x) y", 250, 50, 777777, state="S")
    stat = sampler.parse_stat(raw)
    assert stat.pid == 1234
    assert stat.comm == "FastTreeMP (x) y"
    assert stat.state == "S"
    assert stat.utime_ticks == 250
    assert stat.stime_ticks == 50
    assert stat.starttime_ticks == 777777


def test_identify_only_47_48_fasttree_and_54_iqtree3(tmp_path):
    fasttree, iqtree = make_roots(tmp_path)
    stat = sampler.StatSample(101, "FastTreeMP", "R", 0, 0, 100)
    target = sampler.identify_target(fasttree_argv(fasttree["47"]), stat,
                                     fasttree, iqtree)
    assert target is not None
    assert (target.run, target.tree) == ("47", "A.50000.r2")
    full = sampler.identify_target(fasttree_argv(fasttree["48"], "B.full.r1"),
                                   stat, fasttree, iqtree)
    assert full is not None and (full.run, full.tree) == ("48", "B.full.r1")
    iq_argv = ["/data/home/tusr1/01projects/vmap4/22popstruct.genome/"
               "49run_v4_iqtree3_compare/software/iqtree3", "-s", "x.fa",
               "--prefix", str(iqtree["54"] / "iq3_b50")]
    iq_stat = sampler.StatSample(102, "iqtree3", "R", 0, 0, 101)
    iq_target = sampler.identify_target(iq_argv, iq_stat, fasttree, iqtree)
    assert iq_target is not None
    assert (iq_target.run, iq_target.tree) == ("54", "iq3_b50")
    assert sampler.identify_target(
        fasttree_argv(tmp_path / "30run_v4_fasttree_p0"), stat,
        fasttree, iqtree) is None
    bad_iq = list(iq_argv)
    bad_iq[-1] = str(tmp_path / "49run_v4_iqtree3_compare" / "iq3_b3")
    assert sampler.identify_target(bad_iq, iq_stat, fasttree, iqtree) is None
    assert sampler.identify_target(
        ["/usr/bin/time", "-v", "-o", "x", "FastTreeMP"],
        stat, fasttree, iqtree) is None


def test_scan_requires_same_uid_and_ignores_out_of_scope(tmp_path):
    fasttree, iqtree = make_roots(tmp_path)
    proc = tmp_path / "proc"
    proc.mkdir()
    write_proc(proc, 101, argv=fasttree_argv(fasttree["47"]), utime=10, stime=5)
    write_proc(proc, 102, argv=fasttree_argv(fasttree["48"], "B.full.r1"),
               utime=10, stime=5)
    write_proc(proc, 103, argv=[
        "/data/home/tusr1/01projects/vmap4/22popstruct.genome/"
        "49run_v4_iqtree3_compare/software/iqtree3",
        "--prefix", str(iqtree["54"] / "iq3_b50")],
        utime=10, stime=5, comm="iqtree3")
    write_proc(proc, 104, argv=fasttree_argv(tmp_path / "other"), utime=10, stime=5)
    found = sampler.scan_targets(proc, os.getuid(), fasttree, iqtree)
    assert [(item.run, item.tree, item.pid) for item in found] == [
        ("47", "A.50000.r2", 101), ("48", "B.full.r1", 102),
        ("54", "iq3_b50", 103)]
    assert sampler.scan_targets(proc, os.getuid() + 1, fasttree, iqtree) == []


def test_scan_drivers_matches_only_original_execute_scripts(tmp_path):
    proc = tmp_path / "proc"
    proc.mkdir()
    resume = tmp_path / "fasttree_4dtv_resume.py"
    full = tmp_path / "fasttree_4dtv_full.py"
    write_proc(proc, 201, argv=driver_argv(resume), utime=10, stime=5,
               comm="python")
    write_proc(proc, 202, argv=[
        "/data/home/tusr1/miniconda3/envs/popstruct/bin/python",
        "-B", "-u", str(full), "--wait"], utime=10, stime=5, comm="python")
    write_proc(proc, 203, argv=["/bin/bash", "-c", str(resume), "--execute"],
               utime=10, stime=5, comm="bash")
    scripts = {"47": resume, "48": full}
    found = sampler.scan_drivers(proc, os.getuid(), scripts)
    assert [(item.run, item.pid) for item in found] == [("47", 201)]
    assert sampler.scan_drivers(proc, os.getuid() + 1, scripts) == []


def test_sample_once_hand_calculated_cpu_peak_and_delta(tmp_path):
    fasttree, _ = make_roots(tmp_path)
    proc = tmp_path / "proc"
    proc.mkdir()
    argv = fasttree_argv(fasttree["47"])
    write_proc(proc, 101, argv=argv, utime=250, stime=50,
               threads=4, vmhwm=2048)
    rows1, previous = sampler.sample_once(
        proc, os.getuid(), {}, 100, "2026-12-20T03:00:00Z", fasttree, {})
    row1 = dict(zip(sampler.TSV_FIELDS, rows1[0]))
    # Hand calculation: (250 + 50) / 100 = 3.000 CPU seconds.
    assert row1["cpu_ticks"] == "300"
    assert row1["cpu_seconds"] == "3.000"
    assert row1["delta_cpu_seconds"] == ""
    assert row1["threads"] == "4"
    assert row1["vmhwm_kb"] == "2048"
    assert previous == {(101, 100): 300}

    write_proc(proc, 101, argv=argv, utime=300, stime=80,
               threads=6, vmhwm=4096)
    rows2, previous2 = sampler.sample_once(
        proc, os.getuid(), previous, 100, "2026-12-20T03:01:00Z", fasttree, {})
    row2 = dict(zip(sampler.TSV_FIELDS, rows2[0]))
    # Hand calculation: (300 + 80) / 100 = 3.800; delta = 0.800 s.
    assert row2["cpu_ticks"] == "380"
    assert row2["cpu_seconds"] == "3.800"
    assert row2["delta_cpu_seconds"] == "0.800"
    assert row2["threads"] == "6"
    assert row2["vmhwm_kb"] == "4096"
    assert previous2 == {(101, 100): 380}


def test_pid_reuse_starttime_resets_delta(tmp_path):
    fasttree, _ = make_roots(tmp_path)
    proc = tmp_path / "proc"
    proc.mkdir()
    argv = fasttree_argv(fasttree["47"])
    write_proc(proc, 101, argv=argv, utime=100, stime=50, starttime=100)
    rows1, previous = sampler.sample_once(
        proc, os.getuid(), {}, 100, "t0", fasttree, {})
    assert rows1
    write_proc(proc, 101, argv=argv, utime=5000, stime=1000, starttime=200)
    rows2, previous2 = sampler.sample_once(
        proc, os.getuid(), previous, 100, "t1", fasttree, {})
    row = dict(zip(sampler.TSV_FIELDS, rows2[0]))
    assert row["starttime_ticks"] == "200"
    assert row["cpu_seconds"] == "60.000"
    assert row["delta_cpu_seconds"] == ""
    assert previous2 == {(101, 200): 6000}


def test_process_exit_drops_target_and_permission_error_is_recorded(
        tmp_path, monkeypatch):
    fasttree, _ = make_roots(tmp_path)
    proc = tmp_path / "proc"
    proc.mkdir()
    argv = fasttree_argv(fasttree["47"])
    proc_dir = write_proc(proc, 101, argv=argv, utime=100, stime=50)
    _, previous = sampler.sample_once(proc, os.getuid(), {}, 100, "t0",
                                      fasttree, {})
    with monkeypatch.context() as context:
        context.setattr(sampler, "read_status",
                        lambda path: (_ for _ in ()).throw(
                            PermissionError("denied")))
        rows, previous2 = sampler.sample_once(
            proc, os.getuid(), previous, 100, "t1", fasttree, {})
    row = dict(zip(sampler.TSV_FIELDS, rows[0]))
    assert row["status"] == "permission_denied"
    assert row["cpu_ticks"] == ""
    assert previous2 == {}
    proc_dir.rename(tmp_path / "exited")
    rows, previous3 = sampler.sample_once(
        proc, os.getuid(), previous, 100, "t2", fasttree, {})
    assert rows == []
    assert previous3 == {}


def test_loop_uses_grace_after_targets_exit_and_enforces_limit(tmp_path):
    fasttree, _ = make_roots(tmp_path)
    proc = tmp_path / "proc"
    proc.mkdir()
    proc_dir = write_proc(proc, 101, argv=fasttree_argv(fasttree["47"]),
                          utime=100, stime=50)
    clock = {"t": 0.0}
    sleeps = []

    def sleep_and_exit(seconds):
        sleeps.append(seconds)
        clock["t"] += seconds
        if proc_dir.exists():
            proc_dir.rename(tmp_path / "exited")

    handle = StringIO()
    sampler.run_sampler(
        handle, proc_root=proc, uid=os.getuid(), fasttree_roots=fasttree,
        iqtree_roots={}, interval=60, max_seconds=600,
        monotonic_fn=lambda: clock["t"], sleep_fn=sleep_and_exit,
        stamp_fn=lambda: "2026-12-20T03:00:00Z")
    lines = handle.getvalue().splitlines()
    assert lines[0] == sampler.LOWER_BOUND_NOTE
    assert len(lines) == 3
    assert sleeps == [60.0, 60.0, 60.0]

    write_proc(proc, 102, argv=fasttree_argv(fasttree["47"]), utime=100,
               stime=50, starttime=102)
    clock = {"t": 0.0}
    sleeps.clear()
    handle = StringIO()
    sampler.run_sampler(
        handle, proc_root=proc, uid=os.getuid(), fasttree_roots=fasttree,
        iqtree_roots={}, interval=60, max_seconds=120,
        monotonic_fn=lambda: clock["t"],
        sleep_fn=lambda seconds: (sleeps.append(seconds),
                                  clock.__setitem__("t", clock["t"] + seconds)),
        stamp_fn=lambda: "2026-12-20T03:00:00Z")
    lines = handle.getvalue().splitlines()
    assert len(lines) == 4  # note + header + samples at t=0 and t=60
    assert sleeps == [60, 60]


def test_no_driver_no_targets_takes_three_grace_samples(tmp_path):
    proc = tmp_path / "proc"
    proc.mkdir()
    clock = {"t": 0.0}
    sleeps = []
    handle = StringIO()
    sampler.run_sampler(
        handle, proc_root=proc, uid=os.getuid(), fasttree_roots={},
        iqtree_roots={}, driver_scripts={}, interval=60, max_seconds=600,
        monotonic_fn=lambda: clock["t"],
        sleep_fn=lambda seconds: (sleeps.append(seconds),
                                  clock.__setitem__("t", clock["t"] + seconds)),
        stamp_fn=lambda: "2026-12-20T03:00:00Z")
    assert sleeps == [60, 60]
    assert clock["t"] == 120
    assert len(handle.getvalue().splitlines()) == 2


def test_driver_keeps_sampling_when_54_finishes_first(tmp_path):
    fasttree, iqtree = make_roots(tmp_path)
    proc = tmp_path / "proc"
    proc.mkdir()
    driver_script = tmp_path / "fasttree_4dtv_resume.py"
    write_proc(proc, 201, argv=driver_argv(driver_script), utime=10, stime=5,
               comm="python")
    iq_proc = write_proc(
        proc, 301, argv=iqtree_argv(iqtree["54"] / "iq3_b50"), utime=100,
        stime=50, comm="iqtree3")
    clock = {"t": 0.0}
    sleeps = []

    def sleep_remove_iqtree(seconds):
        sleeps.append(seconds)
        clock["t"] += seconds
        if iq_proc.exists():
            iq_proc.rename(tmp_path / "iq_exited")

    handle = StringIO()
    sampler.run_sampler(
        handle, proc_root=proc, uid=os.getuid(), fasttree_roots=fasttree,
        iqtree_roots=iqtree, driver_scripts={"47": driver_script}, interval=60,
        max_seconds=240, monotonic_fn=lambda: clock["t"],
        sleep_fn=sleep_remove_iqtree,
        stamp_fn=lambda: "2026-12-20T03:00:00Z")
    # 54 exited after the first sample; the live 47 driver keeps the loop going.
    assert sleeps == [60, 60, 60, 60]
    assert clock["t"] == 240
    lines = handle.getvalue().splitlines()
    assert len(lines) == 3
    assert lines[2].split("\t")[1:3] == ["54", "iq3_b50"]


def test_exclusive_tsv_mode_note_and_scope_guards(tmp_path):
    fasttree, _ = make_roots(tmp_path)
    path = tmp_path / "cost.tsv"
    handle = sampler.open_exclusive_tsv(path)
    sampler.write_header(handle)
    handle.close()
    assert stat_module.S_IMODE(path.stat().st_mode) == 0o600
    text = path.read_text()
    assert text.startswith(sampler.LOWER_BOUND_NOTE + "\n")
    assert "\tdelta_cpu_seconds\t" in text
    with pytest.raises(FileExistsError):
        sampler.open_exclusive_tsv(path)
    with pytest.raises(ValueError, match="job root"):
        sampler.ensure_output_outside_jobs(
            fasttree["47"] / "cost.tsv", fasttree, {})
    sampler.ensure_output_outside_jobs(tmp_path / "outside.tsv", fasttree, {})
    link = tmp_path / "linked_root"
    link.symlink_to(fasttree["47"])
    with pytest.raises(ValueError, match="real directory"):
        sampler.validate_job_roots({"47": link}, {})
