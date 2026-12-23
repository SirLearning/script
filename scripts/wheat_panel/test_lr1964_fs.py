"""TDD tests for the minimal 1964 single-subgenome fineSTRUCTURE chain driver.

Most tests use synthetic combine-contract fixtures and a fake ``fs`` executable.
Read-only tests validate the parser against the existing real fs-init probe
XML/state files and the current real D/A combine plan/status plus chromosome
cp_input IDs; no real fineSTRUCTURE run or production combine plan is made.
No K10 label or geographic variable is used.
"""
from __future__ import annotations

import hashlib
import json
import os
import random
import re
import sys
from pathlib import Path

import pytest

import lr1964_fs as fs


N = 4
IDS = ("LR_0001", "LR_0002", "LR_0003", "LR_0004")
C = 0.700000
PROBE_ROOT = Path(
    "/data/home/tusr1/01projects/vmap4/22popstruct.genome/"
    "57run_wheat_lr1964/fs_init_probe_v1"
)
REAL_PROBE_MATRIX = Path(
    "/data/home/tusr1/01projects/vmap4/22popstruct.genome/"
    "56run_wheat_cp_stability/lr24_c_v1/combine/sgA_k5/combine.chunkcounts.out"
)
REAL_ROOT = Path(
    "/data/home/tusr1/01projects/vmap4/22popstruct.genome/57run_wheat_lr1964"
)
REAL_COHORT_IDS = REAL_ROOT / "cohort_v1/lr.ids"
REAL_CP_INPUT_ROOT = REAL_ROOT / "cp_input_v2"
REAL_COHORT_IDS_SHA = "3770d5f8e08238123b46ef51a62996c68da71da6c630b52895c066a06ca87eeb"
REAL_CP_INPUT_IDS_SHA = "2a178eff1ce983b50b95b49fa7c098d6d6b3c501fc0488e6e5a67c2a6e579586"
REAL_D_PLAN = (
    REAL_ROOT
    / "cp_combine_v1/plans/D__48__f8479c19a784__20261221T194333/plan.json"
)
REAL_D_STATUS = (
    REAL_ROOT
    / "cp_combine_v1/runs/D__48__f8479c19a784__20261221T194333/status.json"
)
REAL_A_PLAN = (
    REAL_ROOT
    / "cp_combine_v1/plans/A__48__f8479c19a784__20261221T195636/plan.json"
)
REAL_A_STATUS = (
    REAL_ROOT
    / "cp_combine_v1/runs/A__48__f8479c19a784__20261221T195636/status.json"
)


def _sha256(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def _write_json(path: Path, value: object) -> None:
    path.write_text(
        json.dumps(value, indent=2, sort_keys=True, ensure_ascii=True) + "\n",
        encoding="utf-8",
    )


def _matrix_text(ids: tuple[str, ...], c: float = C) -> str:
    lines = [f"#Cfactor {c!r}", "Recipient " + " ".join(ids)]
    for row_index, ident in enumerate(ids):
        values = ["0" if row_index == column else str(row_index + column + 1) for column in range(len(ids))]
        lines.append(ident + " " + " ".join(values))
    return "\n".join(lines) + "\n"


def _make_contract(
    tmp_path: Path,
    *,
    n: int = N,
    ids: tuple[str, ...] = IDS,
    c: float = C,
    subgenomes: tuple[str, ...] = ("A", "B", "D"),
    semantics_override: dict | None = None,
    status_override: dict | None = None,
    plan_override: dict | None = None,
    cp_variant: str = "ok",
    cp_ids_sha_override: str | None = None,
    cohort_ids_sha_override: str | None = None,
) -> dict[str, Path | float | str]:
    root = tmp_path / "contract"
    root.mkdir(parents=True, exist_ok=True)
    plan_dir = root / "combine" / "plans"
    run_dir = root / "combine" / "runs" / "run_a"
    ids_dir = root / "cohort"
    plan_dir.mkdir(parents=True, exist_ok=True)
    run_dir.mkdir(parents=True, exist_ok=True)
    ids_dir.mkdir(parents=True, exist_ok=True)

    ids = tuple(ids)
    ids_path = ids_dir / "lr.ids"
    ids_path.write_text("\n".join(ids) + "\n", encoding="utf-8")
    ids_sha = _sha256(ids_path)

    selected = tuple(subgenomes)
    if not selected or "A" not in selected:
        raise ValueError("synthetic combine contracts for these tests need subgenome A")
    chromosomes = tuple(
        f"chr{index}{subgenome}"
        for subgenome in selected
        for index in range(1, 8)
    )
    cp_lines = [f"{ident}\t{ident}\t1" for ident in ids]
    if cp_variant == "second_id_mismatch":
        cp_lines[0] = f"{ids[0]}\t{ids[0]}_WRONG\t1"
    elif cp_variant == "order_mismatch":
        cp_lines.reverse()
    elif cp_variant == "flag_zero":
        cp_lines[0] = f"{ids[0]}\t{ids[0]}\t0"
    elif cp_variant == "missing_flag":
        cp_lines[0] = f"{ids[0]}\t{ids[0]}"
    elif cp_variant == "extra_column":
        cp_lines[0] = f"{ids[0]}\t{ids[0]}\t1\tEXTRA"
    elif cp_variant != "ok":
        raise ValueError(f"unknown cp_variant: {cp_variant}")
    cp_root = root / "cp_input_v2"
    cp_text = "\n".join(cp_lines) + "\n"
    for chrom in chromosomes:
        cp_dir = cp_root / chrom
        cp_dir.mkdir(parents=True, exist_ok=True)
        (cp_dir / "lr.ids").write_text(cp_text, encoding="utf-8")
    source_cp_ids_path = cp_root / chromosomes[0] / "lr.ids"
    source_cp_sha = _sha256(source_cp_ids_path)
    combine_by_sg: dict[str, dict] = {}
    matrix_by_sg: dict[str, dict] = {}
    chroms_by_sg: dict[str, list[str]] = {}
    for subgenome in selected:
        sg_dir = run_dir / "combine" / f"sg{subgenome}"
        sg_dir.mkdir(parents=True, exist_ok=True)
        matrix_path = sg_dir / "combine.chunkcounts.out"
        matrix_path.write_text(_matrix_text(ids, c), encoding="utf-8")
        matrix_by_sg[subgenome] = {
            "path": matrix_path,
            "sha256": _sha256(matrix_path),
            "bytes": matrix_path.stat().st_size,
        }
        chroms = [chrom for chrom in chromosomes if chrom.endswith(subgenome)]
        chroms_by_sg[subgenome] = chroms
        roots = [str(run_dir / "merged" / chrom / chrom) for chrom in chroms]
        prefix = sg_dir / "combine"
        outputs = {
            suffix: str(prefix) + f".{suffix}"
            for suffix in fs.COMBINE_OUTPUT_SUFFIXES
        }
        combine_by_sg[subgenome] = {
            "sg_dir": str(sg_dir),
            "output_prefix": str(prefix),
            "roots": roots,
            "argv": [
                str(fs.FS_BIN),
                "combine",
                "-o",
                str(prefix),
                *roots,
            ],
            "command": "",
            "outputs": outputs,
            "stdout_log": str(sg_dir / "stdout.log"),
        }

    semantics = {
        "legacy_24_c_used": False,
        "legacy_24_c_usable_for_1964": False,
        "complete_genome_flag_C_used": False,
        "combine_inputs": list(fs.COMBINE_OUTPUT_SUFFIXES),
        "rows_and_columns_preserved": [n, n],
        "seven_roots_per_subgenome": 7,
        "subgenomes_selected": list(selected),
        "subgenome_status_checks_are_isolated": True,
        "shards_cover_1_to": n,
    }
    if semantics_override:
        semantics.update(semantics_override)
    plan = {
        "schema": fs.COMBINE_PLAN_SCHEMA,
        "stage": "combine_plan_only",
        "created_utc": "2026-12-21T00:00:00Z",
        "target_subgenomes": list(selected),
        "target_chromosomes": list(chromosomes),
        "cohort": {
            "individuals": n,
            "recipient_rows": n,
            "donor_columns": n,
            "chromosomes": list(chromosomes),
            "subgenomes": list(selected),
        },
        "source_cohort": {
            "individuals": n,
            "ids_file": str(source_cp_ids_path),
            "ids_sha256": cp_ids_sha_override or source_cp_sha,
            "cohort_ids_source_path": str(ids_path),
            "cohort_ids_source_sha256": cohort_ids_sha_override or ids_sha,
            "order": "lr.ids tab-order",
        },
        "run_dir": str(run_dir),
        "plan_dir": str(plan_dir),
        "plan_file": str(plan_dir / "plan.json"),
        "frozen_interfaces": {
            "official_fs": {
                "path": str(fs.FS_BIN),
                "sha256": fs.FS_SHA256,
                "source_commit": fs.OFFICIAL_FS_SOURCE_COMMIT,
                "source_manifest_sha256": fs.OFFICIAL_FS_MANIFEST_SHA256,
            }
        },
        "semantics": semantics,
        "subgenomes": {
            subgenome: {
                "chromosomes": chroms_by_sg[subgenome],
                "combine": combine_by_sg[subgenome],
            }
            for subgenome in selected
        },
    }
    if plan_override:
        plan.update(plan_override)
    plan_path = plan_dir / "plan.json"
    _write_json(plan_path, plan)
    plan_sha = _sha256(plan_path)

    stats = {
        "schema": fs.COMBINE_STATISTICS_SCHEMA,
        "status": "complete",
        "plan_sha256": plan_sha,
        "run_dir": str(run_dir),
        "subgenomes": {
            subgenome: {
                "c_factor": c,
                "c_stdout": c,
                "c_abs_difference": 0.0,
                "outputs": {
                    suffix: {
                        "sha256": (
                            matrix_by_sg[subgenome]["sha256"]
                            if suffix == "chunkcounts.out"
                            else "0" * 64
                        ),
                        "bytes": (
                            matrix_by_sg[subgenome]["bytes"]
                            if suffix == "chunkcounts.out"
                            else 0
                        ),
                    }
                    for suffix in fs.COMBINE_OUTPUT_SUFFIXES
                },
            }
            for subgenome in selected
        },
    }
    stats_path = run_dir / "statistics.json"
    _write_json(stats_path, stats)
    stats_sha = _sha256(stats_path)

    diagnostics = {
        "schema": fs.COMBINE_DIAGNOSTICS_SCHEMA,
        "status": "complete",
        "passed": True,
        "plan_sha256": plan_sha,
        "run_dir": str(run_dir),
        "errors": [],
        "checks": {
            "synthetic_contract": {"passed": True},
        },
    }
    diagnostics_path = run_dir / "formal_diagnostics.json"
    _write_json(diagnostics_path, diagnostics)
    diagnostics_sha = _sha256(diagnostics_path)

    status = {
        "schema": fs.COMBINE_STATUS_SCHEMA,
        "stage": "subgenome_combine",
        "status": "complete",
        "validated": True,
        "run_dir": str(run_dir),
        "plan_file": str(plan_path),
        "plan_sha256": plan_sha,
        "cohort": plan["cohort"],
        "run_manifest_file": str(run_dir / "SHA256SUMS"),
        "statistics_file": str(stats_path),
        "statistics_sha256": stats_sha,
        "formal_diagnostics_file": str(diagnostics_path),
        "formal_diagnostics_sha256": diagnostics_sha,
        "tool_exit_code": 0,
        "legacy_24_c_used": False,
        "legacy_24_c_usable_for_1964": False,
        "c_factors": {subgenome: c for subgenome in selected},
    }
    if status_override:
        status.update(status_override)
    status_path = run_dir / "status.json"
    _write_json(status_path, status)
    (run_dir / "SHA256SUMS").write_text(
        ("0" * 64) + "  status.json\n",
        encoding="utf-8",
    )

    matrix_a = matrix_by_sg["A"]
    return {
        "root": root,
        "run_dir": run_dir,
        "plan_path": plan_path,
        "status_path": status_path,
        "stats_path": stats_path,
        "ids_path": ids_path,
        "cp_input_root": cp_root,
        "cp_ids_path": source_cp_ids_path,
        "cp_ids_sha": source_cp_sha,
        "cohort_ids_sha": ids_sha,
        "matrix_path": matrix_a["path"],
        "matrix_sha": matrix_a["sha256"],
        "plan_sha": plan_sha,
        "status_sha": _sha256(status_path),
        "c": c,
    }


_FAKE_FS = r'''#!{python}
import os
import re
import sys
import time
from pathlib import Path


def fail(message: str) -> "NoReturn":
    print(f"ERROR: {message}", file=sys.stderr)
    raise SystemExit(0)


def read_groups(payload):
    return [
        [name for name in group.split(",")]
        for group in re.findall(r"\(([^()]*)\)", payload)
    ]


args = sys.argv[1:]
if not args or args[0] != "finestructure":
    fail("expected finestructure mode")
args = args[1:]
for forbidden in ("-c", "-C", "-T", "-K"):
    if forbidden in args:
        fail(f"{forbidden} is forbidden")
if os.environ.get("LR1964_FAKE_SLEEP"):
    time.sleep(float(os.environ["LR1964_FAKE_SLEEP"]))
if os.environ.get("LR1964_FAKE_ERROR"):
    print("ERROR: No data defined", file=sys.stderr)
    raise SystemExit(0)

state_path = None
state_groups = None
options = {{}}
if args and args[0] == "-e":
    mode = args[1]
    matrix = Path(args[2])
    mcmc = Path(args[3])
    out = Path(args[4])
else:
    mode = "mcmc"
    index = 0
    while index < len(args):
        if args[index] in ("-m", "-s", "-I", "-x", "-y", "-z"):
            options[args[index]] = args[index + 1]
            index += 2
        else:
            break
    if "-m" in options:
        if options["-m"] != "oMCMC":
            fail("initial state requires -m oMCMC")
        if "-I" in options:
            fail("initial state must not also use -I")
        if len(args) - index != 3:
            fail("initial state requires matrix, state, and xml")
        matrix = Path(args[index])
        state_path = Path(args[index + 1])
        out = Path(args[index + 2])
        state_groups = read_groups(state_path.read_text(encoding="utf-8"))
    else:
        if options.get("-I") != "n":
            fail("expected -I n")
        if len(args) - index != 2:
            fail("singleton MCMC requires matrix and xml")
        matrix = Path(args[index])
        out = Path(args[index + 1])

lines = matrix.read_text(encoding="utf-8").splitlines()
cfactor = lines[0].split()[1]
ids = lines[1].split()[1:]


def labels_for(identities):
    if os.environ.get("LR1964_FAKE_DEGENERATE"):
        return list(range(len(identities)))
    if len(identities) >= 4:
        return [0, 0] + list(range(1, len(identities) - 1))
    return [0] * len(identities)


def groups_for(identities, labels):
    grouped = {{}}
    for ident, label in zip(identities, labels):
        grouped.setdefault(label, []).append(ident)
    return [grouped[key] for key in sorted(grouped)]


def labels_from_groups(groups, identities):
    by_id = {{}}
    for group_index, group in enumerate(groups):
        for ident in group:
            if ident in by_id:
                fail("duplicate id in initial state")
            by_id[ident] = group_index
    if set(by_id) != set(identities):
        fail("initial state ids differ from matrix ids")
    return [by_id[ident] for ident in identities]


def labels_from_xml(path, identities):
    blocks = re.findall(
        r"<Iteration\b[^>]*>(.*?)</Iteration>",
        path.read_text(encoding="utf-8"),
        re.DOTALL,
    )
    if not blocks:
        fail("no Iteration blocks in XML")
    match = re.search(r"<Pop>(.*?)</Pop>", blocks[-1], re.DOTALL)
    if match is None:
        fail("no Pop in last XML iteration")
    return labels_from_groups(read_groups(match.group(1)), identities)


def pop_text(identities, labels):
    return "<Pop>" + "".join(
        "(" + ",".join(group) + ")" for group in groups_for(identities, labels)
    ) + "</Pop>"


if mode == "mcmc":
    if state_groups is not None:
        labels = labels_from_groups(state_groups, ids)
        if os.environ.get("LR1964_FAKE_DEGENERATE"):
            labels = list(range(len(ids)))
    else:
        labels = labels_for(ids)
    burnin = int(options["-x"])
    samples = int(options["-y"])
    thin = int(options["-z"])
    numbers = list(range(0, samples, thin))
    if samples % thin == 0:
        numbers.append(samples)
    blocks = []
    for index, number in enumerate(numbers):
        blocks.append(
            "<Iteration>\\n"
            + pop_text(ids, labels)
            + f"\\n<Posterior>{{-1000.0 - index * 0.25}}</Posterior>\\n<K>{{len(set(labels))}}</K>\\n"
            + f"<Number>{{number}}</Number>\\n</Iteration>\\n"
        )
    comment = "Command line: finestructure " + " ".join(args)
    text = (
        "<?xml version = '1.0' encoding = 'UTF-8'?>\\n<outputFile>\\n<header>\\n"
        "<runtype>MCMC</runtype>\\n"
        f"<inflation>{{cfactor}}</inflation>\\n<burnin>{{burnin}}</burnin>\\n"
        f"<mcmclength>{{samples}}</mcmclength>\\n<skip>{{thin}}</skip>\\n"
        f"<datafilename><counts>{{matrix}}</counts></datafilename>\\n"
        "</header>\\n"
        f"<comment>{{comment}}\\nVersion: synthetic\\nSeed: {{options['-s']}}</comment>\\n"
        + "".join(blocks)
        + "</outputFile>\\n"
    )
    out.write_text(text, encoding="utf-8")
else:
    labels = labels_from_xml(mcmc, ids)
    if os.environ.get("LR1964_FAKE_DEGENERATE"):
        labels = list(range(len(ids)))
    if mode == "maxstate":
        out.write_text(pop_text(ids, labels) + "\\n", encoding="utf-8")
    elif mode == "meancoincidence":
        grouped = groups_for(ids, labels)
        rows = ["coincidence," + " " + ", ".join(ids)]
        for ident in ids:
            my_group = next(group for group in grouped if ident in group)
            values = [
                "1" if other in my_group else "0.25"
                for other in ids
            ]
            rows.append(ident + "," + " " + ",".join(values))
        out.write_text("\\n".join(rows) + "\\n", encoding="utf-8")
    else:
        fail(f"unexpected mode {{mode}}")

print("FineStructure completed successfully.")
'''


def _make_fake_fs(tmp_path: Path) -> tuple[Path, str]:
    script = tmp_path / "fake_fs.py"
    fake_text = (
        _FAKE_FS.replace("{python}", sys.executable)
        .replace("{{", "{")
        .replace("}}", "}")
        .replace("\\\\n", "\\n")
    )
    script.write_text(fake_text, encoding="utf-8")
    script.chmod(0o700)
    return script, _sha256(script)


def _run_contract(
    contract: dict[str, Path | float | str],
    tmp_path: Path,
    *,
    expected_individuals: int = N,
    **kwargs,
):
    output_dir = contract["root"] / "chain_A_s4101_kn"
    fake, fake_sha = _make_fake_fs(tmp_path)
    result = fs.run_chain(
        contract["plan_path"],
        contract["status_path"],
        "A",
        output_dir,
        fs_executable=fake,
        fs_sha256=fake_sha,
        allowed_root=contract["root"],
        expected_individuals=expected_individuals,
        execute=True,
        **kwargs,
    )
    return output_dir, result


def test_production_defaults_are_the_requested_timing_defaults() -> None:
    assert fs.N_INDIVIDUALS == 1964
    assert fs.DEFAULT_SEED == 4101
    assert fs.DEFAULT_BURNIN == 100
    assert fs.DEFAULT_SAMPLES == 500
    assert fs.DEFAULT_THIN == 10
    assert fs.DEFAULT_INITIAL_STATE == "singleton"
    assert fs.BALANCED_INITIAL_GROUPS == 32
    assert fs.DEGENERATE_K_VALUES == frozenset({1, 1964})


def test_parser_exposes_timing_defaults_and_no_plan_generation() -> None:
    parser = fs.build_parser()
    args = parser.parse_args(
        [
            "run",
            "--combine-plan",
            "/abs/plan.json",
            "--combine-status",
            "/abs/status.json",
            "--subgenome",
            "A",
            "--output-dir",
            "/abs/out",
            "--execute",
        ]
    )
    assert args.seed == 4101
    assert args.burnin == 100
    assert args.samples == 500
    assert args.thin == 10
    assert args.single_core is False
    assert args.execute is True
    assert args.initial_state == "singleton"
    assert args.initial_state_file is None
    assert not hasattr(args, "dry_run")
    with pytest.raises(SystemExit):
        parser.parse_args(["plan"])

    alternative = parser.parse_args(
        [
            "run",
            "--combine-plan",
            "/abs/plan.json",
            "--combine-status",
            "/abs/status.json",
            "--subgenome",
            "D",
            "--output-dir",
            "/abs/out",
            "--initial-state",
            "balanced",
            "--initial-state-file",
            "/abs/out/initial_state.txt",
            "--execute",
        ]
    )
    assert alternative.initial_state == "balanced"
    assert str(alternative.initial_state_file) == "/abs/out/initial_state.txt"


def test_matrix_readback_is_strict_on_ids_shape_and_c(tmp_path: Path) -> None:
    contract = _make_contract(tmp_path)
    parsed = fs.validate_matrix(contract["matrix_path"], IDS, C)
    assert parsed["rows"] == N
    assert parsed["columns"] == N
    assert parsed["c_factor"] == pytest.approx(C)
    assert parsed["sha256"] == contract["matrix_sha"]

    bad = tmp_path / "bad_matrix"
    bad.write_text(_matrix_text(("LR_0001", "LR_0002", "LR_0003", "LR_000X"), C), encoding="utf-8")
    with pytest.raises(fs.FSRefusal):
        fs.validate_matrix(bad, IDS, C)

    short = tmp_path / "short_matrix"
    short.write_text(_matrix_text(IDS[:3], C), encoding="utf-8")
    with pytest.raises(fs.FSRefusal):
        fs.validate_matrix(short, IDS, C)


def test_initial_state_parser_rejects_bad_ids_lines_and_foreign_labels(tmp_path: Path) -> None:
    good = tmp_path / "good.state"
    good.write_text("(LR_0001,LR_0002)(LR_0003,LR_0004)\n", encoding="utf-8")
    parsed = fs.parse_initial_state(good, IDS)
    assert parsed["cluster_count"] == 2
    assert parsed["groups"] == [["LR_0001", "LR_0002"], ["LR_0003", "LR_0004"]]
    assert parsed["labels"] == [1, 1, 2, 2]
    assert parsed["representatives"] == ["LR_0001", "LR_0003"]
    assert parsed["group_sizes"] == [2, 2]
    assert parsed["sha256"] == _sha256(good)
    assert parsed["bytes"] == good.stat().st_size
    assert parsed["all_ids_exactly_once"] is True
    assert parsed["foreign_group_labels_absent"] is True

    bad_payloads = [
        "Group1:(LR_0001,LR_0002,LR_0003,LR_0004)\n",
        "(LR_0001,LR_0002)(LR_0003,LR_0004)(LR_0005)\n",
        "(LR_0001,LR_0001,LR_0002,LR_0003,LR_0004)\n",
        "(LR_0001,LR_0002,LR_0003)\n",
        "(LR_0001, LR_0002,LR_0003,LR_0004)\n",
        "(LR_0001,LR_0002,LR_0003,LR_0004) extra\n",
        "(LR_0001,LR_0002,LR_0003,LR_0004)\n(LR_0001)\n",
        "()\n",
        "(LR_0001,LR_0002,LR_0003,LR_000X)\n",
    ]
    for index, payload in enumerate(bad_payloads):
        path = tmp_path / f"bad_{index}.state"
        path.write_text(payload, encoding="utf-8")
        with pytest.raises(fs.FSRefusal):
            fs.parse_initial_state(path, IDS)


def test_balanced_initial_state_groups_are_32_fixed_seed_balanced_groups() -> None:
    ids = tuple(f"W{i:04d}" for i in range(1964))
    groups = fs.initial_state_groups(ids, "balanced", 4101)
    shuffled = list(ids)
    random.Random(4101).shuffle(shuffled)
    base, extra = divmod(len(ids), 32)
    expected = []
    offset = 0
    for group_index in range(32):
        size = base + (1 if group_index < extra else 0)
        expected.append(shuffled[offset : offset + size])
        offset += size
    assert groups == expected
    assert len(groups) == 32
    assert [len(group) for group in groups] == [62] * 12 + [61] * 20
    assert [ident for group in groups for ident in group] == shuffled
    assert set(ident for group in groups for ident in group) == set(ids)
    assert fs.initial_state_groups(ids, "balanced", 4101) == expected
    one = fs.initial_state_groups(ids, "one", 4101)
    assert one == [list(ids)]
    with pytest.raises(fs.FSRefusal):
        fs.initial_state_groups(ids[:4], "balanced", 4101)
    with pytest.raises(fs.FSRefusal):
        fs.initial_state_groups(ids[:4], "singleton", 4101)


def test_contract_requires_completed_current_combine_output_contract(tmp_path: Path) -> None:
    contract = _make_contract(tmp_path)
    plan = json.loads(contract["plan_path"].read_text(encoding="utf-8"))
    assert set(plan["subgenomes"]) == set(fs.SUBGENOMES)
    loaded = fs.load_combine_chain_input(
        contract["plan_path"],
        contract["status_path"],
        "A",
        expected_individuals=N,
    )
    assert loaded.ids == IDS
    assert loaded.c_factor == pytest.approx(C)
    assert loaded.matrix_sha256 == contract["matrix_sha"]

    bad_status = _make_contract(
        tmp_path / "failed",
        status_override={"status": "failed", "validated": False, "tool_exit_code": 1},
    )
    with pytest.raises(fs.FSRefusal):
        fs.load_combine_chain_input(
            bad_status["plan_path"],
            bad_status["status_path"],
            "A",
            expected_individuals=N,
        )


def test_selected_subgenome_plan_shape_is_validated_and_runs(tmp_path: Path) -> None:
    contract = _make_contract(tmp_path, subgenomes=("A",))
    plan = json.loads(contract["plan_path"].read_text(encoding="utf-8"))
    assert plan["target_subgenomes"] == ["A"]
    assert plan["cohort"]["chromosomes"] == [f"chr{index}A" for index in range(1, 8)]
    loaded = fs.load_combine_chain_input(
        contract["plan_path"],
        contract["status_path"],
        "A",
        expected_individuals=N,
    )
    assert loaded.subgenome == "A"
    assert loaded.ids == IDS
    _, result = _run_contract(contract, tmp_path)
    assert result["status"] == "complete"
    assert result["readback"]["mcmc"]["iterations"] == 51


def test_contract_refuses_legacy_24_c_semantics(tmp_path: Path) -> None:
    contract = _make_contract(
        tmp_path,
        semantics_override={"legacy_24_c_used": True},
    )
    with pytest.raises(fs.FSRefusal):
        fs.load_combine_chain_input(
            contract["plan_path"],
            contract["status_path"],
            "A",
            expected_individuals=N,
        )


def test_contract_refuses_existing_plan_status_hash_mismatch(tmp_path: Path) -> None:
    contract = _make_contract(tmp_path)
    status = json.loads(contract["status_path"].read_text(encoding="utf-8"))
    status["plan_sha256"] = "0" * 64
    _write_json(contract["status_path"], status)
    with pytest.raises(fs.FSRefusal):
        fs.load_combine_chain_input(
            contract["plan_path"],
            contract["status_path"],
            "A",
            expected_individuals=N,
        )


def test_successful_chain_records_commands_hashes_exit_rss_timing_and_readback(tmp_path: Path) -> None:
    contract = _make_contract(tmp_path)
    output_dir, result = _run_contract(contract, tmp_path, single_core=True)

    assert result["status"] == "complete"
    assert result["formal_result"] is False
    assert result["formal_convergence_supported"] is False
    assert result["multi_chain_aggregation"] is False
    assert result["timing_complete"] is True
    assert result["degenerate"] is False
    assert result["parameters"]["initial_state"] == "singleton"
    assert result["start"]["mode"] == "singleton"
    assert result["start"]["external_start_file"] is None
    assert result["start"]["flag"] == ["-I", "n"]
    assert result["external_start_state_used"] is False
    assert result["initial_state"]["mode"] == "singleton"
    assert result["initial_state"]["file"] is None

    assert result["fs"]["path"] == str(_make_fake_fs(tmp_path)[0])
    assert result["fs"]["sha256"] == _make_fake_fs(tmp_path)[1]
    assert result["fs"]["path"] != str(fs.FS_BIN)
    assert result["input"]["matrix_sha256"] == contract["matrix_sha"]

    for stage_name in ("mcmc", "meancoincidence", "maxstate"):
        stage = result["commands"][stage_name]
        assert stage["exit"] == 0
        assert stage["timed_out"] is False
        assert stage["max_rss_kib"] > 0
        assert stage["max_rss_bytes"] == stage["max_rss_kib"] * 1024
        assert stage["wall_seconds"] > 0
        assert stage["success"] is True
        assert stage["stderr_error_marker"] is False
        assert stage["stderr_sha256"]
        assert stage["stdout_sha256"]
        # The command is absolute, uses the verified official CLI spelling and
        # never overrides c or supplies an initial-state file.
        assert stage["argv"][0] == str(_make_fake_fs(tmp_path)[0])
        assert stage["argv"][1] == "finestructure"
        assert "-c" not in stage["argv"]
        assert "start_state" not in stage["argv"]

    mcmc = result["commands"]["mcmc"]["argv"]
    assert mcmc[mcmc.index("-I") + 1] == "n"
    assert result["commands"]["meancoincidence"]["argv"][2:4] == ["-e", "meancoincidence"]
    assert result["commands"]["maxstate"]["argv"][2:4] == ["-e", "maxstate"]

    assert (output_dir / "mcmc.xml").is_file()
    assert (output_dir / "meancoincidence.csv").is_file()
    assert (output_dir / "maxstate.txt").is_file()
    assert (output_dir / "status.json").is_file()
    assert result["outputs"]["mcmc_xml"]["sha256"] == _sha256(output_dir / "mcmc.xml")
    assert result["outputs"]["meancoincidence"]["sha256"] == _sha256(
        output_dir / "meancoincidence.csv"
    )
    assert result["outputs"]["maxstate"]["sha256"] == _sha256(output_dir / "maxstate.txt")

    readback = result["readback"]
    assert readback["mcmc"]["expected_iterations"] == 51
    assert readback["mcmc"]["iterations"] == 51
    assert readback["mcmc"]["mode_k"] == 3
    assert readback["mcmc"]["mode_fraction"] == pytest.approx(1.0)
    assert readback["mcmc"]["iterations_detail"][0]["labels"] == [1, 1, 2, 3]
    assert readback["mcmc"]["iterations_detail"][-1]["number"] == 500
    assert readback["mcmc"]["iterations_detail"][0]["posterior"] > readback["mcmc"]["iterations_detail"][-1]["posterior"]
    assert readback["mcmc"]["best_posterior"] < 0
    assert readback["maxstate"]["cluster_count"] == 3
    assert readback["maxstate"]["labels"] == [1, 1, 2, 3]
    assert readback["meancoincidence"]["rows"] == N
    assert readback["meancoincidence"]["columns"] == N
    assert readback["meancoincidence"]["symmetric"] is True
    assert readback["meancoincidence"]["diagonal_unit"] is True


def test_seed_and_chain_lengths_are_configurable(tmp_path: Path) -> None:
    contract = _make_contract(tmp_path)
    _, result = _run_contract(
        contract,
        tmp_path,
        seed=4199,
        burnin=0,
        samples=20,
        thin=5,
    )
    assert result["status"] == "complete"
    assert result["parameters"]["seed"] == 4199
    assert result["parameters"]["burnin"] == 0
    assert result["parameters"]["samples"] == 20
    assert result["parameters"]["thin"] == 5
    argv = result["commands"]["mcmc"]["argv"]
    assert argv[argv.index("-s") + 1] == "4199"
    assert argv[argv.index("-x") + 1] == "0"
    assert argv[argv.index("-y") + 1] == "20"
    assert argv[argv.index("-z") + 1] == "5"
    readback = result["readback"]["mcmc"]
    assert readback["iterations"] == 5
    assert readback["expected_numbers"] == [0, 5, 10, 15, 20]
    assert result["degenerate"] is False


def test_one_initial_state_is_explicit_exclusive_and_preserves_iterations(
    tmp_path: Path,
) -> None:
    contract = _make_contract(tmp_path, subgenomes=("A",))
    output_dir = contract["root"] / "chain_A_s4101_kn"
    state_path = output_dir / "initial_state.txt"
    _, result = _run_contract(
        contract,
        tmp_path,
        initial_state="one",
        initial_state_file=state_path,
    )

    assert result["status"] == "complete"
    assert state_path.read_text(encoding="utf-8") == "(" + ",".join(IDS) + ")\n"
    assert result["initial_state"]["mode"] == "one"
    assert result["initial_state"]["file"] == str(state_path)
    assert result["initial_state"]["sha256"] == _sha256(state_path)
    assert result["initial_state"]["bytes"] == state_path.stat().st_size
    assert result["initial_state"]["cluster_count"] == 1
    assert result["initial_state"]["groups"] == [list(IDS)]
    assert result["initial_state"]["group_sizes"] == [N]
    assert result["initial_state"]["labels"] == [1] * N
    assert result["initial_state"]["all_ids_exactly_once"] is True
    assert result["initial_state"]["foreign_group_labels_absent"] is True
    assert result["external_start_state_used"] is True
    assert result["start"]["external_start_file"] == str(state_path)
    assert result["start"]["mode"] == "one"

    mcmc = result["commands"]["mcmc"]["argv"]
    assert mcmc[2:4] == ["-m", "oMCMC"]
    assert "-I" not in mcmc
    assert "-T" not in mcmc
    assert "-K" not in mcmc
    assert "-c" not in mcmc
    assert "-C" not in mcmc
    assert mcmc[-3:] == [
        str(contract["matrix_path"]),
        str(state_path),
        str(output_dir / "mcmc.xml"),
    ]
    assert result["readback"]["initial_state"]["first_iteration_number"] == 0
    assert result["readback"]["initial_state"]["first_iteration_k"] == 1
    assert result["readback"]["initial_state"]["initial_k"] == 1
    assert result["readback"]["initial_state"]["first_iteration_partition_equals_initial"] is True
    assert result["readback"]["mcmc"]["iterations_detail"][0]["k"] == 1
    assert result["readback"]["mcmc"]["iterations_detail"][0]["labels"] == [1] * N
    assert result["readback"]["mcmc"]["iterations_detail"][0]["representatives"] == [
        IDS[0]
    ]
    assert result["readback"]["mcmc"]["iterations_detail"][0]["posterior"] < 0
    assert result["readback"]["maxstate"]["cluster_count"] == 1
    assert result["readback"]["meancoincidence"]["rows"] == N
    assert result["degenerate"] is True
    assert "sampled_k_1" in result["degenerate_reasons"]
    assert result["formal_result"] is False
    assert result["formal_convergence_supported"] is False


def test_balanced_initial_state_has_32_groups_and_runs_without_I(
    tmp_path: Path,
) -> None:
    ids = tuple(f"W{i:04d}" for i in range(64))
    contract = _make_contract(tmp_path, n=len(ids), ids=ids, subgenomes=("A",))
    output_dir = contract["root"] / "chain_A_s4101_kn"
    state_path = output_dir / "initial_state.txt"
    _, result = _run_contract(
        contract,
        tmp_path,
        expected_individuals=len(ids),
        initial_state="balanced",
        initial_state_file=state_path,
        burnin=0,
        samples=20,
        thin=5,
    )
    expected_groups = fs.initial_state_groups(ids, "balanced", 4101)
    expected_text = "".join(
        "(" + ",".join(group) + ")" for group in expected_groups
    ) + "\n"
    assert state_path.read_text(encoding="utf-8") == expected_text
    assert result["initial_state"]["cluster_count"] == 32
    assert result["initial_state"]["group_sizes"] == [2] * 32
    assert result["initial_state"]["all_ids_exactly_once"] is True
    assert result["status"] == "complete"
    mcmc = result["commands"]["mcmc"]["argv"]
    assert mcmc[2:4] == ["-m", "oMCMC"]
    assert "-I" not in mcmc
    assert "-T" not in mcmc
    assert "-K" not in mcmc
    assert result["readback"]["mcmc"]["iterations"] == 5
    first = result["readback"]["mcmc"]["iterations_detail"][0]
    assert first["number"] == 0
    assert first["k"] == 32
    assert first["posterior"] < 0
    assert first["labels"] == result["initial_state"]["labels"]
    assert len(first["representatives"]) == 32
    assert result["readback"]["initial_state"]["first_iteration_partition_equals_initial"] is True
    assert result["readback"]["maxstate"]["cluster_count"] == 32
    assert result["degenerate"] is False
    assert result["formal_result"] is False


def test_initial_state_paths_fail_closed_without_creating_output(tmp_path: Path) -> None:
    contract = _make_contract(tmp_path, subgenomes=("A",))
    fake, fake_sha = _make_fake_fs(tmp_path)
    output_dir = contract["root"] / "chain_A_s4101_kn"
    state_path = output_dir / "initial_state.txt"
    attempts = [
        ("one", None),
        ("one", contract["root"] / "outside.state"),
        ("singleton", state_path),
        ("balanced", state_path),
    ]
    for initial_state, initial_state_file in attempts:
        with pytest.raises(fs.FSRefusal):
            fs.run_chain(
                contract["plan_path"],
                contract["status_path"],
                "A",
                output_dir,
                initial_state=initial_state,
                initial_state_file=initial_state_file,
                fs_executable=fake,
                fs_sha256=fake_sha,
                allowed_root=contract["root"],
                expected_individuals=N,
                execute=True,
            )
        assert not output_dir.exists()


def test_stderr_error_fails_even_with_exit_zero_and_stops_extraction(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    contract = _make_contract(tmp_path)
    monkeypatch.setenv("LR1964_FAKE_ERROR", "1")
    output_dir, result = _run_contract(contract, tmp_path)

    assert result["status"] == "failed"
    assert result["formal_result"] is False
    assert result["timing_complete"] is False
    assert result["commands"]["mcmc"]["exit"] == 0
    assert result["commands"]["mcmc"]["stderr_error_marker"] is True
    assert "stderr_error_marker" in result["commands"]["mcmc"]["failure_reasons"]
    assert "meancoincidence" not in result["commands"]
    assert "maxstate" not in result["commands"]
    assert (output_dir / "status.json").is_file()
    assert result["errors"]


def test_degenerate_K_1964_like_start_is_marked_but_timing_is_allowed(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    contract = _make_contract(tmp_path)
    monkeypatch.setenv("LR1964_FAKE_DEGENERATE", "1")
    _, result = _run_contract(contract, tmp_path)

    # With N=4, the all-singleton solution is K=4.  The code's general rule is
    # K=1 or K=N; the production value is N=1964.
    assert result["status"] == "complete"
    assert result["timing_complete"] is True
    assert result["degenerate"] is True
    assert result["formal_result"] is False
    assert result["formal_convergence_supported"] is False
    assert result["readback"]["maxstate"]["cluster_count"] == N
    assert "maxstate_k" in result["degenerate_reasons"]


def test_timeout_fails_safely(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    contract = _make_contract(tmp_path)
    monkeypatch.setenv("LR1964_FAKE_SLEEP", "5")
    output_dir, result = _run_contract(contract, tmp_path, timeout=0.2)

    assert result["status"] == "failed"
    assert result["formal_result"] is False
    assert result["commands"]["mcmc"]["timed_out"] is True
    assert "timed_out" in result["commands"]["mcmc"]["failure_reasons"]
    assert "meancoincidence" not in result["commands"]
    assert (output_dir / "status.json").is_file()


def test_existing_output_directory_is_refused_without_running(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    contract = _make_contract(tmp_path)
    output_dir = contract["root"] / "existing"
    output_dir.mkdir()
    fake, fake_sha = _make_fake_fs(tmp_path)
    with pytest.raises(fs.FSRefusal):
        fs.run_chain(
            contract["plan_path"],
            contract["status_path"],
            "A",
            output_dir,
            fs_executable=fake,
            fs_sha256=fake_sha,
            allowed_root=contract["root"],
            expected_individuals=N,
            execute=True,
        )


def test_no_execute_refuses_timing_and_creates_nothing(tmp_path: Path) -> None:
    contract = _make_contract(tmp_path)
    output_dir = contract["root"] / "not_created"
    fake, fake_sha = _make_fake_fs(tmp_path)
    with pytest.raises(fs.FSRefusal):
        fs.run_chain(
            contract["plan_path"],
            contract["status_path"],
            "A",
            output_dir,
            fs_executable=fake,
            fs_sha256=fake_sha,
            allowed_root=contract["root"],
            expected_individuals=N,
            execute=False,
        )
    assert not output_dir.exists()


def test_real_fs_init_probe_state_and_xml_formats_are_read_only_compatible() -> None:
    validation_path = PROBE_ROOT / "validation.json"
    if not validation_path.is_file():
        pytest.skip("real fs-init probe validation is not present")
    validation = json.loads(validation_path.read_text(encoding="utf-8"))
    assert validation["inputs"]["binary_sha256"] == fs.FS_SHA256
    matrix_path = Path(validation["inputs"]["matrix"])
    assert _sha256(matrix_path) == validation["inputs"]["matrix_sha256"]
    matrix_lines = matrix_path.read_text(encoding="utf-8").splitlines()
    ids = tuple(matrix_lines[1].split()[1:])
    assert len(ids) == 24
    assert len(validation["runs"]) >= 2
    for run in validation["runs"]:
        fs_argv = run["fs_argv"]
        assert fs_argv[2:4] == ["-m", "oMCMC"]
        for forbidden in ("-I", "-T", "-K"):
            assert forbidden not in fs_argv
        state_path = Path(run["state"])
        state = fs.parse_initial_state(state_path, ids)
        assert state["sha256"] == run["state_sha256"]
        assert state["cluster_count"] == run["initial_k"]
        assert sorted(state["group_sizes"]) == sorted(run["initial_group_sizes"])
        assert state["all_ids_exactly_once"] is True
        assert state["foreign_group_labels_absent"] is True

        xml_path = Path(run["xml"])
        assert _sha256(xml_path) == run["xml_sha256"]
        mcmc = fs.parse_mcmc_xml(
            xml_path,
            ids,
            expected_cfactor=float(run["header"]["inflation"]),
            expected_burnin=run["header"]["burnin"],
            expected_samples=run["header"]["mcmclength"],
            expected_thin=run["header"]["skip"],
            expected_matrix_path=matrix_path,
            expected_state_path=state_path,
            expected_seed=fs.DEFAULT_SEED,
        )
        assert mcmc["iterations"] == run["iteration_count"] == 51
        assert mcmc["expected_iterations"] == 51
        assert [item["number"] for item in mcmc["iterations_detail"]] == run[
            "iteration_numbers"
        ]
        first = mcmc["iterations_detail"][0]
        assert first["number"] == run["first_iteration_number"] == 0
        assert first["k"] == run["first_iteration_k"]
        assert first["labels"] == state["labels"]
        assert first["representatives"] == state["representatives"]
        assert first["posterior"] < 0
        assert mcmc["mode_k"] == run["ks_first_last"][0]


@pytest.mark.parametrize(
    ("cp_variant", "message"),
    [
        ("second_id_mismatch", "second"),
        ("order_mismatch", "order"),
        ("flag_zero", "flag"),
        ("missing_flag", "three"),
        ("extra_column", "three"),
    ],
)
def test_cp_input_three_column_crosscheck_rejects_bad_ids_order_and_flag(
    tmp_path: Path, cp_variant: str, message: str
) -> None:
    contract = _make_contract(tmp_path, subgenomes=("A",), cp_variant=cp_variant)
    with pytest.raises(fs.FSRefusal) as excinfo:
        fs.load_combine_chain_input(
            contract["plan_path"],
            contract["status_path"],
            "A",
            expected_individuals=N,
        )
    assert message in str(excinfo.value).lower()


def test_canonical_cohort_ids_sha_is_strict(tmp_path: Path) -> None:
    contract = _make_contract(
        tmp_path,
        subgenomes=("A",),
        cohort_ids_sha_override="0" * 64,
    )
    with pytest.raises(fs.FSRefusal) as excinfo:
        fs.load_combine_chain_input(
            contract["plan_path"],
            contract["status_path"],
            "A",
            expected_individuals=N,
        )
    assert "sha256" in str(excinfo.value).lower()


def test_cp_input_ids_sha_is_strict(tmp_path: Path) -> None:
    contract = _make_contract(
        tmp_path,
        subgenomes=("A",),
        cp_ids_sha_override="0" * 64,
    )
    with pytest.raises(fs.FSRefusal) as excinfo:
        fs.load_combine_chain_input(
            contract["plan_path"],
            contract["status_path"],
            "A",
            expected_individuals=N,
        )
    assert "sha256" in str(excinfo.value).lower()


def test_real_cp_input_chromosome_ids_are_three_column_consistent_with_canonical() -> None:
    if not REAL_CP_INPUT_ROOT.is_dir() or not REAL_COHORT_IDS.is_file():
        pytest.skip("real cp_input_v2 chromosome ids are not present")
    canonical = tuple(REAL_COHORT_IDS.read_text(encoding="utf-8").splitlines())
    assert len(canonical) == 1964
    assert len(set(canonical)) == 1964
    assert _sha256(REAL_COHORT_IDS) == REAL_COHORT_IDS_SHA
    paths = sorted(REAL_CP_INPUT_ROOT.glob("chr*/lr.ids"))
    assert len(paths) == 21
    for path in paths:
        lines = path.read_text(encoding="utf-8").splitlines()
        assert len(lines) == 1964
        for line, canonical_id in zip(lines, canonical):
            columns = line.split("\t")
            assert columns == [canonical_id, canonical_id, "1"]
        assert _sha256(path) == REAL_CP_INPUT_IDS_SHA


@pytest.mark.parametrize(
    (
        "subgenome",
        "plan_path",
        "status_path",
        "expected_plan_sha",
        "expected_status_sha",
        "expected_c",
        "expected_matrix_sha",
    ),
    [
        (
            "D",
            REAL_D_PLAN,
            REAL_D_STATUS,
            "ef21cdcb55ecdf8dfe6b7df73836499c47ced9b68304fb6ccb371b632647ca96",
            "d6ba72773a3214edf7ec586f386fe444e85dbdb710c6b2e039e2104bcf0f4521",
            0.0366707749,
            "9be448bdefbfe35af49b730b56201abb598b700d67c916ed30492736deea8b14",
        ),
        (
            "A",
            REAL_A_PLAN,
            REAL_A_STATUS,
            "3f4edce56892df5e332e932aff7dcb35f4c7f33ba05466d8708d082aeb087118",
            "17a16276efa386774510625bb2d44407d9ba1e6da6decd031d9bcbaac73711da",
            0.0385572694,
            "beb362d34d4bd795d0167b76177f3ed89f3a8040c91576c643e19e449681e1ca",
        ),
    ],
)
def test_real_d_and_a_plan_status_contract_end_to_end_readback(
    subgenome: str,
    plan_path: Path,
    status_path: Path,
    expected_plan_sha: str,
    expected_status_sha: str,
    expected_c: float,
    expected_matrix_sha: str,
) -> None:
    if not plan_path.is_file() or not status_path.is_file() or not REAL_COHORT_IDS.is_file():
        pytest.skip("real A/D combine plan, status, or canonical ids are not present")
    result = fs.load_combine_chain_input(
        plan_path,
        status_path,
        subgenome,
        expected_individuals=1964,
    )
    canonical = tuple(REAL_COHORT_IDS.read_text(encoding="utf-8").splitlines())
    assert result.subgenome == subgenome
    assert result.plan_sha256 == expected_plan_sha
    assert result.status_sha256 == expected_status_sha
    assert result.ids == canonical
    assert len(result.ids) == 1964
    assert result.ids_sha256 == REAL_COHORT_IDS_SHA
    assert result.c_factor == expected_c
    assert result.matrix_sha256 == expected_matrix_sha
    assert result.matrix_bytes > 0


def test_main_requires_execute_and_absent_real_fs_is_not_invoked(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    contract = _make_contract(tmp_path)
    output_dir = contract["root"] / "cli_not_created"
    fake, fake_sha = _make_fake_fs(tmp_path)
    # Keep the production CLI pinned to the fake only for this parser/refusal
    # test; it is never launched.
    monkeypatch.setattr(fs, "FS_BIN", fake)
    monkeypatch.setattr(fs, "FS_SHA256", fake_sha)
    monkeypatch.setattr(fs, "RUN_ROOT", contract["root"])
    code = fs.main(
        [
            "run",
            "--combine-plan",
            str(contract["plan_path"]),
            "--combine-status",
            str(contract["status_path"]),
            "--subgenome",
            "A",
            "--output-dir",
            str(output_dir),
            "--seed",
            "4101",
            "--burnin",
            "100",
            "--samples",
            "500",
            "--thin",
            "10",
            "--timeout",
            "1800",
            "--single-core",
        ]
    )
    assert code != 0
    assert not output_dir.exists()


@pytest.fixture
def contract(tmp_path: Path) -> dict:
    return _make_contract(tmp_path)
