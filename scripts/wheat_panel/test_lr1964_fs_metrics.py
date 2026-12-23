"""Tests for read-only metrics over completed 1964 three-stage FS chains.

Synthetic fixtures use N=40 and never execute fineSTRUCTURE. The real test
inspects only the completed D_balanced_s4101 timing chain; it does not inspect
any incomplete long-chain collection or create run outputs.
"""
from __future__ import annotations

import csv
import hashlib
import io
import json
import shutil
from pathlib import Path

import pytest

import lr1964_fs as fs
import lr1964_fs_metrics as metrics


N = 40
IDS = tuple(f"LR_{index:04d}" for index in range(1, N + 1))
C = 0.250000
REAL_ROOT = Path(
    "/data/home/tusr1/01projects/vmap4/22popstruct.genome/57run_wheat_lr1964"
)
REAL_IDS = REAL_ROOT / "cohort_v1/lr.ids"
REAL_IDS_SHA = "3770d5f8e08238123b46ef51a62996c68da71da6c630b52895c066a06ca87eeb"
REAL_TIMING_CHAIN = REAL_ROOT / "fs_timing_v1/D_balanced_s4101"
REAL_EXTENDED_ROOT = REAL_ROOT / "fs_extended_v1"


def _sha_bytes(data: bytes) -> str:
    return hashlib.sha256(data).hexdigest()


def _sha_file(path: Path) -> str:
    return _sha_bytes(path.read_bytes())


def _write(path: Path, text: str) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(text, encoding="utf-8")


def _write_bytes(path: Path, data: bytes) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_bytes(data)


def _state(groups: list[list[str]]) -> str:
    return "".join("(" + ",".join(group) + ")" for group in groups)


def _groups_from_labels(labels: list[int]) -> list[list[str]]:
    groups: dict[int, list[str]] = {}
    for ident, label in zip(IDS, labels):
        groups.setdefault(label, []).append(ident)
    return [groups[label] for label in sorted(groups)]


def _xml(
    matrix: Path,
    state: Path,
    seed: int,
    burnin: int,
    samples: int,
    thin: int,
    traces: list[list[list[str]]],
    posteriors: list[float],
) -> str:
    numbers = list(range(0, samples + 1, thin))
    lines = [
        '<?xml version="1.0"?>',
        "<fs>",
        (
            f"<comment>Command line: finestructure -m oMCMC -s {seed} "
            f"-x{burnin} -y{samples} -z{thin} {matrix} {state}\nSeed: {seed}</comment>"
        ),
        "<runtype>MCMC</runtype>",
        "<inflation>{}</inflation>".format(C),
        f"<burnin>{burnin}</burnin>",
        f"<mcmclength>{samples}</mcmclength>",
        f"<skip>{thin}</skip>",
        f"<datafilename><counts>{matrix}</counts></datafilename>",
    ]
    for groups, posterior, number in zip(traces, posteriors, numbers):
        lines.extend(
            [
                "<Iteration>",
                f"<Pop>{_state(groups)}</Pop>",
                f"<Posterior>{posterior}</Posterior>",
                f"<K>{len(groups)}</K>",
                f"<Number>{number}</Number>",
                "</Iteration>",
            ]
        )
    lines.append("</fs>")
    return "\n".join(lines) + "\n"


def _coincidence(traces: list[list[list[str]]]) -> str:
    membership = []
    for groups in traces:
        row = {}
        for label, group in enumerate(groups, 1):
            for ident in group:
                row[ident] = label
        membership.append(row)
    buffer = io.StringIO()
    writer = csv.writer(buffer, lineterminator="\n")
    writer.writerow(["Coincidence", *IDS])
    for left in IDS:
        row = []
        for right in IDS:
            same = sum(
                1
                for mapping in membership
                if mapping[left] == mapping[right]
            )
            row.append(f"{same / len(membership):.15g}")
        writer.writerow([left, *row])
    return buffer.getvalue()


def _make_chain(
    root: Path,
    sg: str,
    mode: str,
    seed: int,
    *,
    matrix: Path,
    ids_path: Path,
    ids_sha: str,
    fs_path: Path,
    fs_sha: str,
    run_dir: str,
    source_files: dict[str, Path],
    one_single_group_chain: bool,
    corrupt_output_sha: bool = False,
    corrupt_source_sha: bool = False,
) -> None:
    chain_dir = root / sg / f"{sg}_{mode}_s{seed}"
    chain_dir.mkdir(parents=True)
    initial_groups = fs.initial_state_groups(IDS, mode, seed)
    initial_text = _state(initial_groups) + "\n"
    initial_path = chain_dir / "initial_state.txt"
    _write_bytes(initial_path, initial_text.encode("utf-8"))
    initial = fs.parse_initial_state(initial_path, IDS)

    part1 = [list(IDS)]
    part2 = [list(IDS[:20]), list(IDS[20:])]
    part3 = [list(IDS[:10]), list(IDS[10:20]), list(IDS[20:])]
    if one_single_group_chain:
        traces = [part1, part1, part1]
        posteriors = [-5.0, -5.0, -5.0]
        maxstate_groups = part1
    else:
        traces = [part3, part2, part2]
        posteriors = [-3.0, -2.0, -2.5]
        maxstate_groups = part2

    mcmc_path = chain_dir / "mcmc.xml"
    _write(
        mcmc_path,
        _xml(
            matrix,
            initial_path,
            seed,
            10,
            20,
            10,
            traces,
            posteriors,
        ),
    )
    maxstate_path = chain_dir / "maxstate.txt"
    _write(maxstate_path, "<Pop>" + _state(maxstate_groups) + "</Pop>\n")
    mean_path = chain_dir / "meancoincidence.csv"
    _write(mean_path, _coincidence(traces))

    mcmc = fs.parse_mcmc_xml(
        mcmc_path,
        IDS,
        expected_cfactor=C,
        expected_burnin=10,
        expected_samples=20,
        expected_thin=10,
        expected_matrix_path=matrix,
        expected_state_path=initial_path,
        expected_seed=seed,
    )
    maxstate = fs.parse_maxstate(maxstate_path, IDS)
    fs.parse_meancoincidence(mean_path, IDS)
    mcmc_sha = _sha_file(mcmc_path)
    maxstate_sha = _sha_file(maxstate_path)
    mean_sha = _sha_file(mean_path)
    initial_sha = _sha_file(initial_path)

    stdout_paths = {}
    stderr_paths = {}
    commands = {}
    for stage in ("mcmc", "meancoincidence", "maxstate"):
        stdout = chain_dir / f"{stage}.stdout"
        stderr = chain_dir / f"{stage}.stderr"
        _write(stdout, "Running in fs mode\nFineStructure completed successfully.\n")
        _write_bytes(stderr, b"")
        stdout_paths[stage] = stdout
        stderr_paths[stage] = stderr
        commands[stage] = {
            "exit": 0,
            "success": True,
            "timed_out": False,
            "failure_reasons": [],
            "stdout_path": str(stdout),
            "stdout_sha256": _sha_file(stdout),
            "stderr_path": str(stderr),
            "stderr_sha256": _sha_file(stderr),
            "stdout_success_marker": True,
            "stdout_error_marker": False,
            "stderr_error_marker": False,
            "stderr_bytes": 0,
        }

    degenerate = one_single_group_chain
    status = {
        "schema": fs.FS_STATUS_SCHEMA,
        "stage": "single_subgenome_timing",
        "status": "complete",
        "result_class": "timing_only",
        "timing_only": True,
        "timing_complete": True,
        "formal_result": False,
        "formal_analysis_allowed": False,
        "formal_convergence_supported": False,
        "formal_eligible": False,
        "k10_used": False,
        "geography_used": False,
        "legacy_24_c_used": False,
        "degenerate": degenerate,
        "degenerate_k_values": [1, N],
        "degenerate_reasons": ["all_saved_states_single_group"] if degenerate else [],
        "errors": [],
        "warnings": [],
        "seed": seed,
        "subgenome": sg,
        "single_chain": True,
        "multi_chain_aggregation": False,
        "external_start_state_used": True,
        "fs_invoked": True,
        "output_dir": str(chain_dir),
        "parameters": {
            "burnin": 10,
            "samples": 20,
            "thin": 10,
            "timeout_seconds": 1800.0,
            "single_core": True,
            "seed": seed,
            "start_mode": mode,
            "initial_state": mode,
            "initial_state_file": str(initial_path),
        },
        "start": {
            "mode": mode,
            "initial_population": "explicit_state_file",
            "initial_k": initial["cluster_count"],
            "external_start_file": str(initial_path),
            "initial_state_sha256": initial_sha,
        },
        "initial_state": {
            "mode": mode,
            "file": str(initial_path),
            "seed": seed if mode == "balanced" else None,
            "generator_seed": seed if mode == "balanced" else None,
            "expected_group_count": 32 if mode == "balanced" else 1,
            "cluster_count": initial["cluster_count"],
            "sha256": initial_sha,
            "file_inside_output": True,
        },
        "input": {
            "c_factor": C,
            "individuals": N,
            "ids": list(IDS),
            "ids_path": str(ids_path),
            "ids_sha256": "0" * 64 if corrupt_source_sha else ids_sha,
            "matrix_path": str(matrix),
            "matrix_sha256": _sha_file(matrix),
            "matrix_bytes": matrix.stat().st_size,
            "run_dir": run_dir,
            **{
                f"{name}_path": str(path) for name, path in source_files.items()
            },
            **{
                f"{name}_sha256": _sha_file(path)
                for name, path in source_files.items()
            },
            "runtime_fs_path": str(fs_path),
            "runtime_fs_sha256": fs_sha,
        },
        "fs": {
            "path": str(fs_path),
            "sha256": fs_sha,
            "expected_sha256": fs_sha,
        },
        "commands": commands,
        "outputs": {
            "mcmc_xml": {
                "path": str(mcmc_path),
                "sha256": "0" * 64 if corrupt_output_sha else mcmc_sha,
                "bytes": mcmc_path.stat().st_size,
            },
            "maxstate": {
                "path": str(maxstate_path),
                "sha256": maxstate_sha,
                "bytes": maxstate_path.stat().st_size,
            },
            "meancoincidence": {
                "path": str(mean_path),
                "sha256": mean_sha,
                "bytes": mean_path.stat().st_size,
            },
        },
        "readback": {
            "initial_state": {
                "sha256": initial_sha,
                "initial_k": initial["cluster_count"],
                "mode": mode,
            },
            "mcmc": {
                "xml_sha256": mcmc_sha,
                "iterations": mcmc["iterations"],
                "mode_k": mcmc["mode_k"],
                "mode_fraction": mcmc["mode_fraction"],
                "k_counts": mcmc["k_counts"],
            },
            "maxstate": {
                "text_sha256": maxstate_sha,
                "cluster_count": maxstate["cluster_count"],
            },
            "meancoincidence": {
                "csv_sha256": mean_sha,
                "rows": N,
                "columns": N,
                "symmetric": True,
                "diagonal_unit": True,
            },
        },
    }
    _write(chain_dir / "status.json", json.dumps(status, indent=2) + "\n")


def _make_fixture(
    root: Path,
    *,
    design: metrics.RunDesign,
    omit: set[tuple[str, str, int]] | None = None,
    duplicate: bool = False,
    corrupt_output_sha: set[tuple[str, str, int]] | None = None,
    corrupt_source_sha: set[tuple[str, str, int]] | None = None,
) -> tuple[Path, Path]:
    omit = omit or set()
    corrupt_output_sha = corrupt_output_sha or set()
    corrupt_source_sha = corrupt_source_sha or set()
    ids_path = root / "cohort_v1/lr.ids"
    _write(ids_path, "\n".join(IDS) + "\n")
    ids_sha = _sha_file(ids_path)
    fs_path = root / "fs_fixture"
    _write(fs_path, "fixture fs; never executed\n")
    fs_sha = _sha_file(fs_path)
    controller = root / "_controller"
    _write(controller / "controller.log", "controller log; not a chain\n")
    _write(controller / "final_summary.json", '{"controller": true}\n')
    _write(controller / "driver_logs" / "driver.log", "driver log; not a chain\n")
    _write(controller / "status.json", '{"kind": "controller-not-a-chain"}\n')
    _write(root / "controller.log", "top-level controller log; not a chain\n")
    _write(root / "summary.json", '{"kind": "top-level-summary-not-a-chain"}\n')
    first_status = None
    for sg in design.subgenomes:
        matrix = root / f"source/{sg}/combine.chunkcounts.out"
        _write(matrix, f"# fixture matrix for {sg}\n")
        source_files = {
            "plan": root / f"source/{sg}/plan.json",
            "status": root / f"source/{sg}/status.json",
            "statistics": root / f"source/{sg}/statistics.json",
            "formal_diagnostics": root / f"source/{sg}/formal_diagnostics.json",
        }
        for name, path in source_files.items():
            _write(path, json.dumps({"fixture": name, "sg": sg}) + "\n")
        run_dir = str(root / f"combine_run/{sg}")
        for mode in ("balanced", "one"):
            for seed in design.seeds_by_mode[mode]:
                identity = (sg, mode, seed)
                if identity in omit:
                    continue
                one_single_group_chain = identity == ("D", "one", 4204)
                _make_chain(
                    root,
                    sg,
                    mode,
                    seed,
                    matrix=matrix,
                    ids_path=ids_path,
                    ids_sha=ids_sha,
                    fs_path=fs_path,
                    fs_sha=fs_sha,
                    run_dir=run_dir,
                    source_files=source_files,
                    one_single_group_chain=one_single_group_chain,
                    corrupt_output_sha=identity in corrupt_output_sha,
                    corrupt_source_sha=identity in corrupt_source_sha,
                )
                if first_status is None:
                    first_status = root / sg / f"{sg}_{mode}_s{seed}/status.json"
    if duplicate and first_status is not None:
        duplicate_dir = first_status.parent.parent / "duplicate_chain"
        duplicate_dir.mkdir()
        shutil.copyfile(first_status, duplicate_dir / "status.json")
    return ids_path, fs_path


def test_scan_chain_candidates_real_nested_layout(tmp_path: Path) -> None:
    root = tmp_path / "extended"
    root.mkdir()
    design = metrics.RunDesign(
        expected_individuals=N,
        expected_burnin=10,
        expected_samples=20,
        expected_thin=10,
    )
    _make_fixture(root, design=design)
    candidates = metrics._scan_chain_candidates(root)
    observed = {path.relative_to(root).as_posix() for path in candidates}
    expected = {
        f"{sg}/{sg}_{mode}_s{seed}"
        for sg in design.subgenomes
        for mode in ("balanced", "one")
        for seed in design.seeds_by_mode[mode]
    }
    assert observed == expected
    assert all(path.parent.name in {"A", "B", "D"} for path in candidates)
    assert all(not path.is_symlink() for path in candidates)
    assert all(not path.name.startswith("_") for path in candidates)


def test_scan_chain_candidates_rejects_symlinked_chain_dir(tmp_path: Path) -> None:
    root = tmp_path / "extended"
    (root / "A").mkdir(parents=True)
    external = tmp_path / "external_chain"
    external.mkdir()
    _write(external / "status.json", "{}\n")
    (root / "A/A_balanced_s4201").symlink_to(external, target_is_directory=True)
    with pytest.raises((metrics.MetricsRefusal, fs.FSRefusal)):
        metrics._scan_chain_candidates(root, ("A",))


def test_real_18_chain_nested_discovery_preflight() -> None:
    expected, identities = metrics._discover_chains(
        REAL_EXTENDED_ROOT, metrics.DEFAULT_DESIGN
    )
    assert len(expected) == 18
    assert set(identities) == set(expected)
    for (sg, mode, seed), path in identities.items():
        assert path.parent == REAL_EXTENDED_ROOT / sg
        assert path.name == f"{sg}_{mode}_s{seed}"
        assert (path / "status.json").is_file()
    assert (REAL_EXTENDED_ROOT / "_controller").is_dir()


def test_adjusted_rand_contract() -> None:
    assert metrics.adjusted_rand([1, 1, 2, 2], [1, 1, 2, 2]) == 1.0
    assert metrics.adjusted_rand([1, 1, 2, 2], [2, 2, 1, 1]) == 1.0
    assert metrics.adjusted_rand([7, 7, 7, 7], [9, 9, 9, 9]) == 1.0
    assert metrics.adjusted_rand([7, 7, 7, 7], [1, 1, 2, 2]) == 0.0
    assert metrics.adjusted_rand([1, 2, 3, 4], [1, 2, 3, 4]) == 1.0
    assert metrics.adjusted_rand([1, 2, 3, 4], [1, 1, 1, 1]) == 0.0
    with pytest.raises(metrics.MetricsRefusal):
        metrics.adjusted_rand([1], [1])


def test_representative_highest_mean_then_lower_seed() -> None:
    chains = [
        {"chain_id": "A_one_s4206", "seed": 4206},
        {"chain_id": "A_balanced_s4201", "seed": 4201},
        {"chain_id": "A_one_s4205", "seed": 4205},
    ]
    selected, tied = metrics._pick_representative(
        chains,
        {"A_one_s4206": 0.9, "A_balanced_s4201": 0.8, "A_one_s4205": 0.8},
    )
    assert selected["chain_id"] == "A_one_s4206"
    assert tied == ["A_one_s4206"]
    selected, tied = metrics._pick_representative(
        chains,
        {"A_one_s4206": 0.8, "A_balanced_s4201": 0.8, "A_one_s4205": 0.8},
    )
    assert selected["chain_id"] == "A_balanced_s4201"
    assert tied == ["A_one_s4206", "A_balanced_s4201", "A_one_s4205"]


def test_complete_six_chain_summary_outputs_exclusive(tmp_path: Path) -> None:
    root = tmp_path / "run"
    root.mkdir()
    design = metrics.RunDesign(
        expected_individuals=N,
        expected_burnin=10,
        expected_samples=20,
        expected_thin=10,
    )
    ids_path, _fs_path = _make_fixture(root, design=design)
    out_dir = tmp_path / "metrics"
    summary = metrics.summarize_run(root, ids_path, out_dir, design=design)

    assert summary["schema"] == metrics.SCHEMA
    assert summary["status"] == "complete"
    assert summary["scope"] == "complete_design_set"
    assert summary["formal_result"] is False
    assert summary["formal_convergence_supported"] is False
    assert summary["formal_eligible"] is False
    assert summary["k_selection_performed"] is False
    assert summary["consensus_partition_produced"] is False
    assert summary["k10_used"] is False
    assert summary["geography_used"] is False
    assert summary["probability_stage_used"] is False
    assert summary["posterior_source"] == metrics.POSTERIOR_SOURCE
    assert summary["posterior_scope"] == metrics.POSTERIOR_SCOPE
    assert summary["all_source_ids_retained"] is True
    assert summary["maxstate_labels_retained"] is True
    assert summary["validation"]["six_chain_set_complete"] is True
    assert summary["validation"]["expected_chains"] == 18
    assert summary["validation"]["chain_count"] == 18
    assert summary["validation"]["unique_chain_identities"] == 18
    assert summary["validation"]["all_three_stages_successful"] is True

    for sg in ("A", "B", "D"):
        local = summary["per_subgenome"][sg]
        assert local["chain_count"] == 6
        assert local["complete"] is True
        assert local["representative"]["seed"] == 4201
        assert local["representative"]["formal"] is False
        if sg == "D":
            assert local["representative"]["mean_ari"] == pytest.approx(0.8)
            assert local["representative"]["tie_chain_ids"] == [
                "D_balanced_s4201",
                "D_balanced_s4202",
                "D_balanced_s4203",
                "D_one_s4205",
                "D_one_s4206",
            ]
        else:
            assert local["representative"]["mean_ari"] == pytest.approx(1.0)
            assert local["representative"]["tie_chain_ids"] == [
                f"{sg}_balanced_s4201",
                f"{sg}_balanced_s4202",
                f"{sg}_balanced_s4203",
                f"{sg}_one_s4204",
                f"{sg}_one_s4205",
                f"{sg}_one_s4206",
            ]
        assert local["ari_by_relation"]["within_balanced"]["count"] == 3
        assert local["ari_by_relation"]["within_one"]["count"] == 3
        assert local["ari_by_relation"]["cross_start_mode"]["count"] == 9
        assert local["ari_by_relation"]["within_balanced"]["mean"] == 1.0
        assert local["stable_candidate_cluster_count"] == (2 if sg != "D" else 0)
        assert local["representative_cluster_count"] == (2 if sg != "D" else 2)
    assert summary["per_subgenome"]["D"]["warnings"] == [
        "all_saved_states_are_single_group",
        "all_saved_states_equal_initial_partition",
        "constant_K_in_saved_states",
        "initial_state_is_single_group",
        "no_observed_partition_change_limited_mixing_evidence",
        "status_degenerate",
        "status_degenerate_reason:all_saved_states_single_group",
    ]
    assert summary["mandatory_diagnostics"]["no_observed_partition_change_chains"] == [
        "D_one_s4204"
    ]
    assert summary["mandatory_diagnostics"]["all_saved_states_single_group_chains"] == [
        "D_one_s4204"
    ]
    assert summary["mandatory_diagnostics"]["status_degenerate_chains"] == [
        "D_one_s4204"
    ]
    assert len(summary["mandatory_diagnostics"]["single_group_initial_chains"]) == 9
    assert summary["required_limitations"]["representative"]

    outputs = {record["name"]: record for record in summary["outputs"]}
    assert sorted(outputs) == [
        "chain_metrics.tsv",
        "k_trajectory.tsv",
        "maxstate_labels.tsv",
        "pair_metrics.tsv",
        "representative_cluster_support.tsv",
    ]
    for name, record in outputs.items():
        path = out_dir / name
        assert path.exists()
        assert record["sha256"] == _sha_file(path)
        assert record["bytes"] == path.stat().st_size
    assert (out_dir / "summary.json").exists()

    label_lines = (out_dir / "maxstate_labels.tsv").read_text(encoding="utf-8").splitlines()
    assert len(label_lines) == 1 + N * 18
    pair_lines = (out_dir / "pair_metrics.tsv").read_text(encoding="utf-8").splitlines()
    assert len(pair_lines) == 1 + 45
    trajectory_lines = (out_dir / "k_trajectory.tsv").read_text(encoding="utf-8").splitlines()
    assert len(trajectory_lines) == 1 + 18 * 3
    support_lines = (
        out_dir / "representative_cluster_support.tsv"
    ).read_text(encoding="utf-8").splitlines()
    assert len(support_lines) == 1 + 2 * 6 * 3
    support_rows = list(
        csv.DictReader(io.StringIO("\n".join(support_lines)), delimiter="\t")
    )
    assert all(row["stable_candidate"] == "true" for row in support_rows if row["sg"] != "D")
    assert all(row["stable_candidate"] == "false" for row in support_rows if row["sg"] == "D")
    assert any(
        "minimum_best_match_jaccard_below_0.90" in row["failure_reasons"]
        for row in support_rows
        if row["sg"] == "D"
    )
    with pytest.raises(metrics.MetricsRefusal):
        metrics.summarize_run(root, ids_path, out_dir, design=design)


def test_missing_chain_fails_closed(tmp_path: Path) -> None:
    design = metrics.RunDesign(
        expected_individuals=N,
        expected_burnin=10,
        expected_samples=20,
        expected_thin=10,
        subgenomes=("A",),
    )
    root = tmp_path / "run"
    root.mkdir()
    ids_path, _ = _make_fixture(
        root,
        design=design,
        omit={("A", "one", 4206)},
    )
    out_dir = tmp_path / "metrics"
    with pytest.raises(metrics.MetricsRefusal, match="missing expected chain"):
        metrics.summarize_run(root, ids_path, out_dir, design=design)
    assert not out_dir.exists()


def test_duplicate_chain_identity_fails_closed(tmp_path: Path) -> None:
    design = metrics.RunDesign(
        expected_individuals=N,
        expected_burnin=10,
        expected_samples=20,
        expected_thin=10,
        subgenomes=("A",),
    )
    root = tmp_path / "run"
    root.mkdir()
    ids_path, _ = _make_fixture(root, design=design, duplicate=True)
    with pytest.raises(metrics.MetricsRefusal, match="duplicate chain identities"):
        metrics.summarize_run(root, ids_path, tmp_path / "metrics", design=design)


def test_recorded_source_sha_mismatch_fails_closed(tmp_path: Path) -> None:
    design = metrics.RunDesign(
        expected_individuals=N,
        expected_burnin=10,
        expected_samples=20,
        expected_thin=10,
        subgenomes=("A",),
    )
    root = tmp_path / "run"
    root.mkdir()
    ids_path, _ = _make_fixture(
        root,
        design=design,
        corrupt_source_sha={("A", "balanced", 4201)},
    )
    with pytest.raises(metrics.MetricsRefusal, match="source ID SHA"):
        metrics.summarize_run(root, ids_path, tmp_path / "metrics", design=design)


def test_recorded_output_sha_mismatch_fails_closed(tmp_path: Path) -> None:
    design = metrics.RunDesign(
        expected_individuals=N,
        expected_burnin=10,
        expected_samples=20,
        expected_thin=10,
        subgenomes=("A",),
    )
    root = tmp_path / "run"
    root.mkdir()
    ids_path, _ = _make_fixture(
        root,
        design=design,
        corrupt_output_sha={("A", "balanced", 4201)},
    )
    with pytest.raises(metrics.MetricsRefusal, match="SHA differs from status"):
        metrics.summarize_run(root, ids_path, tmp_path / "metrics", design=design)


def test_real_completed_timing_chain_read_only() -> None:
    summary = metrics.inspect_chain(REAL_TIMING_CHAIN, REAL_IDS)
    assert summary["scope"] == "single_chain_read_only_trial"
    assert summary["formal_result"] is False
    assert summary["formal_convergence_supported"] is False
    assert summary["formal_eligible"] is False
    assert summary["probability_stage_used"] is False
    assert summary["posterior_source"] == metrics.POSTERIOR_SOURCE
    assert summary["all_source_ids_retained"] is True
    assert summary["maxstate_labels_retained"] is True
    assert summary["inputs"]["ids_sha256"] == REAL_IDS_SHA
    assert summary["validation"]["six_chain_set_complete"] is False
    assert summary["validation"]["six_chain_set_validation_performed"] is False
    chain = summary["chain"]
    assert chain["chain_id"] == "D_balanced_s4101"
    assert chain["initial_k"] == 32
    assert chain["maxstate_k"] == 43
    assert chain["metrics"]["iterations"] == 51
    assert chain["metrics"]["mode_k"] == 38
    assert chain["metrics"]["xml_posterior_late_minus_early_mean"] != 0.0
    assert len(chain["k_trajectory"]) == 51
    assert len(chain["maxstate_labels"]) == 1964
    assert len(set(chain["maxstate_labels"])) == 43
    assert chain["maxstate_cluster_sizes"] == sorted(
        __import__("collections").Counter(chain["maxstate_labels"]).values()
    )
    assert chain["warnings"] == []
    assert chain["flags"]["single_group_initial"] is False
    assert chain["flags"]["no_observed_partition_change"] is False
    assert summary["mandatory_diagnostics"]["no_observed_partition_change_chains"] == []
    assert summary["required_limitations"]["set_design"]
