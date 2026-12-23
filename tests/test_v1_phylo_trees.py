#!/usr/bin/env python
"""Small tests for scripts/v1_phylo_trees.py.

The ready-run fixture uses synthetic filter markers/Pfiles and a fake
``v1_phylo_4dtv.py``.  The synthetic FastTree success test then runs the real
FastTreeMP on a four-taxon/24-site alignment and the real
``v1_phylo_root.py``.  It also covers non-monophyletic outgroups: the driver
continues the other subgenomes, retains diagnostics, and reports a partial
nonzero result rather than a complete run.
"""

from __future__ import annotations

import gzip
import hashlib
import json
import os
from pathlib import Path
import sys
import tempfile

os.environ.setdefault("NUMBA_DISABLE_JIT", "1")
os.environ.setdefault(
    "NUMBA_CACHE_DIR",
    str(Path(tempfile.gettempdir()) / "v1_phylo_trees_test_numba_cache"),
)
sys.dont_write_bytecode = True

import pytest

from scripts import v1_phylo_filter as v1f
from scripts import v1_phylo_trees as v1t

RUN_NAME = "58run_v1_phylo"
CORE = {
    "A": ("A_core1", "A_core2"),
    "B": ("B_core1", "B_core2"),
    "D": ("D_core1", "D_core2"),
}
OUTGROUP = {
    "A": ("A_einkorn1", "A_einkorn2"),
    "B": ("B_speltoides1", "B_speltoides2"),
    "D": ("D_L2_1", "D_L2_2"),
}
TREE = {
    subgenome: CORE[subgenome] + OUTGROUP[subgenome]
    for subgenome in v1t.SUBGENOMES
}
SITE_COUNT = 24
FILTER_SCRIPT_PATH = (
    Path(__file__).resolve().parents[1] / "scripts" / "v1_phylo_filter.py"
)
FILTER_SCRIPT_SHA256 = hashlib.sha256(FILTER_SCRIPT_PATH.read_bytes()).hexdigest()
FILTER_MAIN_DIR_NAME = "main_v1"
FILTER_POPDEP_DIR_NAME = "popdep_keep80"
FILTER_PLINK2_NAME = "fake_plink2"
SUCCESS_ATTEMPT = "20261221T120000000000Z-aaaaaaaa"
SUCCESS_TIMESTAMP = "2026-12-21T12:00:30+00:00"
OLD_ATTEMPT = "20261221T110000000000Z-bbbbbbbb"
OLD_TIMESTAMP = "2026-12-21T11:00:30+00:00"
NEW_ATTEMPT = "20261221T130000000000Z-cccccccc"
NEW_TIMESTAMP = "2026-12-21T13:00:30+00:00"
TIED_ATTEMPT = "20261221T120000000000Z-dddddddd"


def _filter_script_record() -> dict[str, str]:
    return {
        "path": str(FILTER_SCRIPT_PATH),
        "sha256": FILTER_SCRIPT_SHA256,
    }


def _filter_rule_params() -> dict[str, object]:
    return {
        "site_rule_version": "v1db2",
        "source": "main_v1",
        "popdep": "keep80",
        "snps_only": "just-acgt",
        "min_mac": 5,
        "f_panel": 0.6,
        "het_tail": "upper",
        "het_alpha_requested": 1e-6,
        "het_alpha_requested_hex": (1e-6).hex(),
        "het_helper_alpha": 9.999999999999997e-07,
        "het_helper_alpha_hex": (9.999999999999997e-07).hex(),
        "het_keep_rule": "drop if P < 1e-6; keep if P >= 1e-6",
        "het_helper_keep_condition": "helper keeps iff P > HET_HELPER_ALPHA",
        "multiallelic_policy": "reject",
        "old_info_used": False,
        "pvar_zst": False,
        "pvar_extract_guard": "plink2_final_variant_count_equals_n_pass",
    }


def _filter_counts_fields() -> dict[str, object]:
    return {
        "site_rule_version": "v1db2",
        "het_keep_rule": "drop if P < 1e-6; keep if P >= 1e-6",
        "het_alpha_requested": "1e-06",
        "het_alpha_requested_hex": (1e-6).hex(),
        "het_helper_alpha": "9.999999999999997e-07",
        "het_helper_alpha_hex": (9.999999999999997e-07).hex(),
        "het_helper_keep_condition": "helper keeps iff P > HET_HELPER_ALPHA",
        "pvar_extract_guard": "plink2_final_variant_count_equals_n_pass",
        "pvar_extract_guard_ok": "true",
        "empty": "false",
        "old_info_used": "false",
        "pvar_zst": "false",
        "alpha": 9.999999999999997e-07,
        "het_filter": True,
        "min_mac": 5,
        "f_panel": 0.6,
        "n_pass": 1,
        "n_final_variants": 1,
    }


FAKE_FOURDTV_SOURCE = '''\
#!/usr/bin/env python
import argparse
import hashlib
import json
import os
from pathlib import Path

SITE_COUNT = 24


def read_ids(path):
    return [line.strip() for line in path.read_text().splitlines() if line.strip()]


def sequence(role, index, nonmono):
    if nonmono:
        prefix = "A" * 16 if index % 2 == 0 else "G" * 16
        suffix = "C" * 8 if role == "core" else "T" * 8
        return prefix + suffix
    prefix = "A" * 16 if role == "core" else "G" * 16
    suffix = "C" * 8 if index % 2 == 0 else "T" * 8
    return prefix + suffix


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--run-dir", type=Path, required=True)
    parser.add_argument("--stage", default="all")
    args = parser.parse_args()
    run = args.run_dir
    nonmono_env = os.environ.get("FAKE_4DTV_NONMONO", "")
    if nonmono_env == "1":
        nonmono_groups = {"A", "B", "D"}
    else:
        nonmono_groups = {item for item in nonmono_env.split(",") if item}
    for sg in ("A", "B", "D"):
        nonmono = sg in nonmono_groups
        core = read_ids(run / "samples" / f"{sg}.core.txt")
        outgroup = read_ids(run / "samples" / f"{sg}.outgroup.txt")
        tree = read_ids(run / "samples" / f"{sg}.tree.txt")
        sequences = {}
        for index, sample in enumerate(core):
            sequences[sample] = sequence("core", index, nonmono)
        for index, sample in enumerate(outgroup):
            sequences[sample] = sequence("outgroup", index, nonmono)
        fasta_text = "".join(f">{sample}\\n{sequences[sample]}\\n" for sample in tree)
        fasta_bytes = fasta_text.encode("utf-8")
        group = run / "fourdtv" / "by_group" / sg
        group.mkdir(parents=True, exist_ok=False)
        fasta_name = f"{sg}.4dtv.fa"
        (group / fasta_name).write_bytes(fasta_bytes)
        done = {
            "schema": "v1_phylo_4dtv.group.v1",
            "status": "complete",
            "subgenome": sg,
            "usable_sites": SITE_COUNT,
            "tree_samples": len(tree),
            "core_samples": len(core),
            "outgroup_samples": len(outgroup),
            "counts": {
                "usable_sites": SITE_COUNT,
                "ts_usable": 0,
                "tv_usable": 0,
                "all_N_leaves": 0,
            },
            "outputs": {
                fasta_name: {
                    "bytes": len(fasta_bytes),
                    "sha256": hashlib.sha256(fasta_bytes).hexdigest(),
                }
            },
            "checks": [
                {
                    "check": "all_N_leaves",
                    "observed": 0,
                    "expected": 0,
                    "ok": True,
                    "detail": "",
                }
            ],
        }
        (group / "done.json").write_text(
            json.dumps(done, indent=2, sort_keys=True) + "\\n", encoding="utf-8"
        )
    print(json.dumps({"status": "ok"}))


if __name__ == "__main__":
    main()
'''


def _write_text(path: Path, text: str) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(text, encoding="utf-8")


def _build_samples(run_dir: Path) -> None:
    samples = run_dir / "samples"
    samples.mkdir(parents=True, exist_ok=False)
    for subgenome in v1t.SUBGENOMES:
        _write_text(
            samples / f"{subgenome}.core.txt",
            "".join(f"{sample}\n" for sample in CORE[subgenome]),
        )
        _write_text(
            samples / f"{subgenome}.outgroup.txt",
            "".join(f"{sample}\n" for sample in OUTGROUP[subgenome]),
        )
        _write_text(
            samples / f"{subgenome}.tree.txt",
            "".join(f"{sample}\n" for sample in TREE[subgenome]),
        )


def _filter_inputs(tmp_path: Path) -> dict[str, Path]:
    return {
        "main_dir": tmp_path / FILTER_MAIN_DIR_NAME,
        "popdep_dir": tmp_path / FILTER_POPDEP_DIR_NAME,
        "plink2": tmp_path / FILTER_PLINK2_NAME,
    }


def _build_filter_inputs(tmp_path: Path) -> None:
    inputs = _filter_inputs(tmp_path)
    main_dir = inputs["main_dir"]
    popdep_dir = inputs["popdep_dir"]
    plink2 = inputs["plink2"]
    main_dir.mkdir(parents=True, exist_ok=True)
    popdep_dir.mkdir(parents=True, exist_ok=True)
    plink2.write_text("#!/bin/sh\nprintf 'PLINK v2.00 synthetic\\n'\n", encoding="utf-8")
    plink2.chmod(0o755)
    for number in v1t.TREE_ARMS:
        arm = f"chr{number:03d}"
        subgenome = v1t.SUBGENOME_BY_ARM[number]
        source = main_dir / f"{arm}.plink2"
        _write_text(
            Path(f"{source}.pgen"),
            f"{arm}.source.pgen\n",
        )
        _write_text(
            Path(f"{source}.pvar"),
            "#CHROM\tPOS\tID\tREF\tALT\n"
            f"{number}\t1\t{arm}.source\tA\tC\n",
        )
        _write_text(
            Path(f"{source}.psam"),
            "#FID\tIID\n"
            + "".join(f"{sample}\t{sample}\n" for sample in CORE[subgenome]),
        )
        with gzip.open(
            popdep_dir / f"{arm}.popdep.cv_reliable.keep80.bed.gz",
            "wt",
            encoding="utf-8",
        ) as handle:
            handle.write(f"{number}\t100\t200\n")


def _write_failure_marker(
    audit: Path,
    *,
    attempt: str,
    timestamp_utc: str | None,
    stage: str,
    error: str,
) -> None:
    payload: dict[str, object] = {
        "schema": v1t.FILTER_FAILURE_SCHEMA,
        "status": "failed",
        "arm": "chr001",
        "attempt": attempt,
        "stage": stage,
        "error": error,
    }
    if timestamp_utc is not None:
        payload["timestamp_utc"] = timestamp_utc
    _write_text(
        audit / f"chr001.failed.{attempt}.json",
        json.dumps(payload, indent=2, sort_keys=True) + "\n",
    )


def _build_filter(run_dir: Path, mode: str, tmp_path: Path) -> None:
    if mode == "missing_markers":
        return
    inputs = _filter_inputs(tmp_path)
    main_dir = inputs["main_dir"]
    popdep_dir = inputs["popdep_dir"]
    plink2 = inputs["plink2"]
    pfile_dir = run_dir / "v1_phylo"
    audit = pfile_dir / "audit"
    audit.mkdir(parents=True, exist_ok=False)
    layout = v1f.Layout(
        run_dir=run_dir,
        main_dir=main_dir,
        popdep_dir=popdep_dir,
        plink2=plink2,
        samples_dir=run_dir / "samples",
        out_dir=pfile_dir,
        audit_dir=audit,
        work_dir=run_dir / "v1_phylo_work",
    )
    plink2_version = v1f._plink2_version(plink2)
    for number in v1t.TREE_ARMS:
        arm = f"chr{number:03d}"
        outputs = {}
        subgenome = v1t.SUBGENOME_BY_ARM[number]
        for extension in ("pgen", "pvar", "psam"):
            name = f"{arm}.plink2.{extension}"
            path = pfile_dir / name
            missing = mode == "missing_pfile" and arm == "chr001" and extension == "pgen"
            if not missing:
                if extension == "pvar":
                    path.write_text(
                        "#CHROM\tPOS\tID\tREF\tALT\n"
                        f"{arm}\t1\t{arm}.v1\tA\tC\n",
                        encoding="utf-8",
                    )
                elif extension == "psam":
                    psam_core = (
                        CORE[subgenome][:1]
                        if mode == "missing_psam_core"
                        else CORE[subgenome]
                    )
                    path.write_text(
                        "#FID\tIID\n"
                        + "".join(
                            f"{sample}\t{sample}\n"
                            for sample in psam_core
                        ),
                        encoding="utf-8",
                    )
                else:
                    path.write_text(f"{arm}.pgen\n", encoding="utf-8")
            outputs[extension] = (
                {"path": str(path), "size": 0}
                if missing
                else v1f._stat_fingerprint(path)
            )
        keep_path = run_dir / "samples" / f"{subgenome}.core.txt"
        keep = v1f.KeepList(
            label=subgenome,
            path=keep_path,
            ids=CORE[subgenome],
            sha256=hashlib.sha256(keep_path.read_bytes()).hexdigest(),
        )
        counts = {
            **v1f._counts_labels(arm, keep),
            **_filter_counts_fields(),
        }
        counts_path = audit / f"{arm}.filter.tsv"
        counts_fields = list(counts)
        _write_text(
            counts_path,
            "\t".join(counts_fields)
            + "\n"
            + "\t".join(str(counts[key]) for key in counts_fields)
            + "\n",
        )
        marker = {
            "schema": v1t.FILTER_SUCCESS_SCHEMA,
            "status": "success",
            "arm": arm,
            "sub_genome": subgenome,
            "empty": False,
            "attempt": SUCCESS_ATTEMPT,
            "timestamp_utc": SUCCESS_TIMESTAMP,
            "run_dir": str(run_dir),
            "main_dir": str(main_dir),
            "popdep_dir": str(popdep_dir),
            "source_prefix": str(main_dir / f"{arm}.plink2"),
            "keep": {
                "label": keep.label,
                "path": str(keep.path),
                "n": len(keep.ids),
                "sha256": keep.sha256,
            },
            "inputs": v1f._input_fingerprint(layout, arm, keep),
            "input_validation_policy": v1f.INPUT_VALIDATION_POLICY,
            "counts_path": str(counts_path),
            "counts_sha256": v1f._sha256_file(counts_path),
            "counts_file": v1f._stat_fingerprint(counts_path),
            "plink2": str(plink2),
            "plink2_version": plink2_version,
            "pvar_zst": False,
            "script": _filter_script_record(),
            "params": _filter_rule_params(),
            "counts": counts,
            "outputs": outputs,
        }
        _write_text(
            audit / f"{arm}.success.json",
            json.dumps(marker, indent=2, sort_keys=True) + "\n",
        )
    if mode == "failure_marker":
        _write_failure_marker(
            audit,
            attempt="synthetic",
            timestamp_utc=None,
            stage="synthetic",
            error="synthetic dependency failure",
        )
    elif mode == "historical_failure_marker":
        _write_failure_marker(
            audit,
            attempt=OLD_ATTEMPT,
            timestamp_utc=OLD_TIMESTAMP,
            stage="synthetic",
            error="historical synthetic failure",
        )
    elif mode == "new_failure_marker":
        _write_failure_marker(
            audit,
            attempt=NEW_ATTEMPT,
            timestamp_utc=NEW_TIMESTAMP,
            stage="synthetic",
            error="new synthetic failure",
        )
    elif mode == "tied_failure_marker":
        _write_failure_marker(
            audit,
            attempt=TIED_ATTEMPT,
            timestamp_utc=SUCCESS_TIMESTAMP,
            stage="synthetic",
            error="tied synthetic failure",
        )


def _write_fake_fourdtv(tmp_path: Path) -> Path:
    path = tmp_path / "fake_v1_phylo_4dtv.py"
    _write_text(path, FAKE_FOURDTV_SOURCE)
    return path


def _cli_args(
    run_dir: Path,
    fake_fourdtv: Path,
    *,
    execute: bool,
    min_memory_gib: float = 0.0,
    min_free_disk_gib: float = 0.0,
    admission_timeout: float = 1.0,
) -> list[str]:
    inputs = _filter_inputs(run_dir.parent)
    args = [
        "--run-dir",
        str(run_dir),
        "--stats-python",
        sys.executable,
        "--fourdtv-script",
        str(fake_fourdtv),
        "--filter-script",
        str(FILTER_SCRIPT_PATH),
        "--main-dir",
        str(inputs["main_dir"]),
        "--popdep-dir",
        str(inputs["popdep_dir"]),
        "--plink2",
        str(inputs["plink2"]),
        "--fasttree-threads",
        str(v1t.FASTTREE_THREADS),
        "--nice",
        "19",
        "--wait-timeout",
        "1",
        "--poll-seconds",
        "0.05",
        "--filter-grace-seconds",
        "0",
        "--fourdtv-timeout",
        "30",
        "--fasttree-timeout",
        "120",
        "--root-timeout",
        "30",
        "--min-memory-gib",
        str(min_memory_gib),
        "--min-free-disk-gib",
        str(min_free_disk_gib),
        "--max-load-per-cpu",
        "1000",
        "--admission-timeout",
        str(admission_timeout),
        "--admission-poll",
        "0.05",
    ]
    args.append("--execute" if execute else "--dry-run")
    return args


def _tree_snapshot(root: Path) -> dict[str, tuple[int, int, str]]:
    result: dict[str, tuple[int, int, str]] = {}
    for path in sorted(root.rglob("*")):
        if path.is_file():
            stat = path.stat()
            result[str(path.relative_to(root))] = (
                stat.st_size,
                stat.st_mtime_ns,
                hashlib.sha256(path.read_bytes()).hexdigest(),
            )
    return result


def _ready_run(tmp_path: Path, mode: str = "valid") -> tuple[Path, Path]:
    run_dir = tmp_path / RUN_NAME
    _build_samples(run_dir)
    _build_filter_inputs(tmp_path)
    _build_filter(run_dir, mode, tmp_path)
    return run_dir, _write_fake_fourdtv(tmp_path)


def _rewrite_success_marker(
    run_dir: Path, arm: str, mutate
) -> None:
    path = run_dir / "v1_phylo" / "audit" / f"{arm}.success.json"
    marker = json.loads(path.read_text(encoding="utf-8"))
    mutate(marker)
    _write_text(
        path,
        json.dumps(marker, indent=2, sort_keys=True) + "\n",
    )


@pytest.mark.parametrize(
    "mode,expected_issue",
    [
        ("missing_markers", "filter_incomplete"),
        ("failure_marker", "filter_failure_marker"),
        ("new_failure_marker", "filter_failure_marker"),
        ("tied_failure_marker", "filter_failure_marker"),
        ("missing_pfile", "filter_success_invalid"),
        ("missing_psam_core", "filter_success_invalid"),
    ],
)
def test_dependency_failure_refuses_before_writing(
    tmp_path: Path,
    capsys: pytest.CaptureFixture[str],
    mode: str,
    expected_issue: str,
) -> None:
    run_dir, fake_fourdtv = _ready_run(tmp_path, mode)
    assert v1t.main(_cli_args(run_dir, fake_fourdtv, execute=False)) == 2
    report = json.loads(capsys.readouterr().out)
    assert report["schema"] == v1t.PREFLIGHT_SCHEMA
    assert report["status"] == "blocked"
    assert expected_issue in {issue["code"] for issue in report["issues"]}
    assert not (run_dir / "trees").exists()
    assert not (run_dir / "fourdtv").exists()

    if mode == "missing_markers":
        assert v1t.main(_cli_args(run_dir, fake_fourdtv, execute=True)) == 2
        wait_report = json.loads(capsys.readouterr().out)
        assert wait_report["status"] == "blocked"
        assert wait_report["reason"] in {"filter_not_running", "filter_timeout"}
        assert not (run_dir / "trees").exists()


def test_historical_failure_marker_is_superseded_by_current_success(
    tmp_path: Path,
    capsys: pytest.CaptureFixture[str],
) -> None:
    run_dir, fake_fourdtv = _ready_run(tmp_path, "historical_failure_marker")
    assert v1t.main(_cli_args(run_dir, fake_fourdtv, execute=False)) == 0
    report = json.loads(capsys.readouterr().out)
    assert report["status"] == "ok"
    assert report["filter"]["failure_markers"] == []
    assert len(report["filter"]["superseded_failure_markers"]) == 1
    superseded = report["filter"]["superseded_failure_markers"][0]
    assert superseded["attempt"] == OLD_ATTEMPT
    assert superseded["superseded_by_attempt"] == SUCCESS_ATTEMPT
    assert report["filter_validation"]["ok"] is True
    assert not (run_dir / "trees").exists()
    assert not (run_dir / "fourdtv").exists()

    scan = v1t.inspect_filter(
        run_dir, v1t.load_samples(run_dir), FILTER_SCRIPT_PATH
    )
    assert scan["complete"] is True
    assert scan["failure_markers"] == []
    wait = v1t.wait_for_filter(
        run_dir,
        v1t.load_samples(run_dir),
        filter_script=FILTER_SCRIPT_PATH,
        timeout=0.2,
        poll=0.05,
        grace=0.05,
    )
    assert wait["ok"] is True
    assert wait["status"] == "ready"


def test_new_failure_marker_is_not_superseded_by_older_success(
    tmp_path: Path,
    capsys: pytest.CaptureFixture[str],
) -> None:
    run_dir, fake_fourdtv = _ready_run(tmp_path, "new_failure_marker")
    assert v1t.main(_cli_args(run_dir, fake_fourdtv, execute=True)) == 2
    report = json.loads(capsys.readouterr().out)
    assert report["schema"] == v1t.WAIT_SCHEMA
    assert report["status"] == "blocked"
    assert report["reason"] == "filter_failure_marker"
    assert report["filter"]["failure_markers"][0]["reason"] == (
        "failure attempt is newer than or tied with success"
    )
    assert not (run_dir / "trees").exists()
    assert not (run_dir / "fourdtv").exists()


@pytest.mark.parametrize(
    "section,key,value,needle",
    [
        (
            "params",
            "het_keep_rule",
            "drop if P <= 1e-6; keep if P > 1e-6",
            "params.het_keep_rule",
        ),
        ("params", "site_rule_version", "v1db1", "params.site_rule_version"),
        ("params", "het_helper_alpha", 1e-6, "params.het_helper_alpha"),
        (
            "counts",
            "het_keep_rule",
            "drop if P <= 1e-6; keep if P > 1e-6",
            "counts.het_keep_rule",
        ),
        ("counts", "alpha", 1e-6, "counts.alpha"),
        (
            "counts",
            "pvar_extract_guard_ok",
            "false",
            "counts.pvar_extract_guard_ok",
        ),
        ("counts", "n_final_variants", 2, "final count mismatch"),
    ],
)
def test_success_marker_requires_current_filter_contract(
    tmp_path: Path,
    capsys: pytest.CaptureFixture[str],
    section: str,
    key: str,
    value: object,
    needle: str,
) -> None:
    run_dir, fake_fourdtv = _ready_run(tmp_path)

    def mutate(marker: dict) -> None:
        marker[section][key] = value

    _rewrite_success_marker(run_dir, "chr001", mutate)
    assert v1t.main(_cli_args(run_dir, fake_fourdtv, execute=False)) == 2
    report = json.loads(capsys.readouterr().out)
    assert report["status"] == "blocked"
    assert "filter_success_invalid" in {
        issue["code"] for issue in report["issues"]
    }
    invalid = [
        item for item in report["filter"]["invalid"] if item["arm"] == "chr001"
    ]
    assert len(invalid) == 1
    assert needle in invalid[0]["error"]
    assert not (run_dir / "trees").exists()
    assert not (run_dir / "fourdtv").exists()


def test_success_markers_must_match_current_filter_script_sha(
    tmp_path: Path,
    capsys: pytest.CaptureFixture[str],
) -> None:
    run_dir, fake_fourdtv = _ready_run(tmp_path)

    def mutate(marker: dict) -> None:
        marker["script"]["sha256"] = "0" * 64

    _rewrite_success_marker(run_dir, "chr042", mutate)
    assert v1t.main(_cli_args(run_dir, fake_fourdtv, execute=False)) == 2
    report = json.loads(capsys.readouterr().out)
    assert report["status"] == "blocked"
    assert "filter_success_invalid" in {
        issue["code"] for issue in report["issues"]
    }
    invalid = report["filter"]["invalid"]
    assert [item["arm"] for item in invalid] == ["chr042"]
    assert "current filter script" in invalid[0]["error"]
    assert "0" * 64 in invalid[0]["error"]
    assert report["filter"]["filter_script"] == _filter_script_record()
    assert not (run_dir / "trees").exists()
    assert not (run_dir / "fourdtv").exists()


def test_all_stale_filter_markers_do_not_pass_as_one_version(
    tmp_path: Path,
    capsys: pytest.CaptureFixture[str],
) -> None:
    run_dir, fake_fourdtv = _ready_run(tmp_path)
    stale_sha = "f" * 64
    for number in v1t.TREE_ARMS:
        arm = f"chr{number:03d}"

        def mutate(marker: dict, value: str = stale_sha) -> None:
            marker["script"]["sha256"] = value

        _rewrite_success_marker(run_dir, arm, mutate)
    assert v1t.main(_cli_args(run_dir, fake_fourdtv, execute=False)) == 2
    report = json.loads(capsys.readouterr().out)
    assert report["status"] == "blocked"
    assert len(report["filter"]["invalid"]) == len(v1t.TREE_ARMS)
    assert all(
        "current filter script" in item["error"]
        for item in report["filter"]["invalid"]
    )
    assert not (run_dir / "trees").exists()
    assert not (run_dir / "fourdtv").exists()


@pytest.mark.skipif(
    not Path(v1t.DEFAULT_FASTTREE).is_file(),
    reason="FastTreeMP is not available at the default path",
)
def test_synthetic_fasttree_root_success_and_refuses_rewrite(
    tmp_path: Path,
    capsys: pytest.CaptureFixture[str],
) -> None:
    run_dir, fake_fourdtv = _ready_run(tmp_path)
    args = _cli_args(run_dir, fake_fourdtv, execute=True)
    assert v1t.main(args) == 0, capsys.readouterr().err
    captured = capsys.readouterr()
    summary = json.loads(captured.out)
    assert summary["schema"] == v1t.RUN_SCHEMA
    assert summary["status"] == "complete"
    assert summary["failures"] == []
    assert summary["unresolved_roots"] == []
    assert summary["fourdtv"]["exit_code"] == 0
    assert summary["admission_pre_fourdtv"]["ok"] is True
    assert summary["admission_pre_fourdtv"]["disk_ok"] is True
    assert summary["admission"]["ok"] is True
    assert summary["filter_validation"]["ok"] is True
    assert summary["filter_validation"]["script"] == _filter_script_record()
    assert summary["filter_validation"]["validated_arms"] == [
        f"chr{number:03d}" for number in v1t.TREE_ARMS
    ]
    assert summary["scripts"]["filter_script"] == FILTER_SCRIPT_SHA256
    assert summary["settings"]["fasttree_threads"] == v1t.FASTTREE_THREADS
    assert summary["settings"]["fasttree_concurrency"] == 3
    assert summary["settings"]["fasttree_seed"] == v1t.FASTTREE_SEED
    assert summary["settings"]["blas_threads"] == 1
    assert summary["settings"]["fasttree_support"] == v1t.FASTTREE_SUPPORT
    assert summary["settings"]["fourdtv_timeout_seconds"] == 30.0
    assert summary["settings"]["min_memory_gib"] == 0.0
    assert summary["settings"]["min_free_disk_gib"] == 0.0
    assert summary["settings"]["admission_timeout_seconds"] == 1.0

    for subgenome in v1t.SUBGENOMES:
        tree = run_dir / "trees" / f"{subgenome}.nwk"
        rooted = run_dir / "trees" / "root" / subgenome / "rooted.nwk"
        qc_path = run_dir / "trees" / "root" / subgenome / "qc.json"
        assert tree.is_file()
        assert rooted.is_file()
        qc = json.loads(qc_path.read_text())
        assert qc["status"] == "ok"
        assert qc["tips"] == {
            "total": 4,
            "core": 2,
            "outgroup": 2,
        }
        assert qc["verification"] == {
            key: True for key in v1t.ROOT_VERIFICATION_FLAGS
        }

        fasttree = summary["fasttree"][subgenome]
        assert fasttree["status"] == "ok"
        assert fasttree["seed"] == 20261213
        assert fasttree["threads"] == v1t.FASTTREE_THREADS
        assert fasttree["support"] == v1t.FASTTREE_SUPPORT
        command = fasttree["command"]
        assert command[0] == "/usr/bin/nice"
        assert command[1:3] == ["-n", "19"]
        assert "-nt" in command
        assert "-gtr" in command
        assert "-nosupport" not in command
        seed_index = command.index("-seed")
        assert command[seed_index + 1] == str(v1t.FASTTREE_SEED)
        assert fasttree["validation"]["leaf_set_match"] is True
        assert fasttree["validation"]["log_complete"] is True
        assert fasttree["max_rss_kib"] is not None
        assert fasttree["max_rss_kib"] > 0
        assert (run_dir / "trees" / "logs" / f"fasttree.{subgenome}.time.txt").is_file()
        assert (run_dir / "trees" / "logs" / f"root.{subgenome}.time.txt").is_file()

        root = summary["roots"][subgenome]
        assert root["status"] == "rooted"
        assert root["exit_code"] == 0
        outgroup_index = root["command"].index("--outgroup")
        assert root["command"][outgroup_index + 1].endswith(
            f"/samples/{subgenome}.outgroup.txt"
        )
        assert root["command"][0] == "/usr/bin/nice"

    done = json.loads((run_dir / "trees" / "done.json").read_text())
    assert done["schema"] == v1t.DONE_SCHEMA
    assert done["status"] == "complete"
    assert done["unresolved_roots"] == []
    assert set(done["trees"]) == set(v1t.SUBGENOMES)
    assert set(done["roots"]) == set(v1t.SUBGENOMES)
    assert done["scripts"]["filter_script"] == FILTER_SCRIPT_SHA256
    assert done["filter"]["script"] == _filter_script_record()
    assert done["filter"]["validation"]["ok"] is True

    # The driver writes only under trees/ and delegates fourdtv/; the original
    # fixture also owns samples/ and v1_phylo/.
    assert {path.name for path in run_dir.iterdir()} == {
        "samples",
        "v1_phylo",
        "fourdtv",
        "trees",
    }

    before = _tree_snapshot(run_dir / "trees")
    assert v1t.main(args) == 2
    refusal = json.loads(capsys.readouterr().out)
    assert refusal["status"] == "blocked"
    assert "not empty" in refusal["reason"]
    assert _tree_snapshot(run_dir / "trees") == before


@pytest.mark.skipif(
    not Path(v1t.DEFAULT_FASTTREE).is_file(),
    reason="FastTreeMP is not available at the default path",
)
def test_nonmonophyletic_outgroup_keeps_diagnostic_and_continues(
    tmp_path: Path,
    capsys: pytest.CaptureFixture[str],
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    monkeypatch.setenv("FAKE_4DTV_NONMONO", "1")
    run_dir, fake_fourdtv = _ready_run(tmp_path)
    assert v1t.main(_cli_args(run_dir, fake_fourdtv, execute=True)) == 1
    summary = json.loads(capsys.readouterr().out)
    assert summary["status"] == "partial"
    assert summary["failures"] == []
    assert summary["unresolved_roots"] == list(v1t.SUBGENOMES)

    for subgenome in v1t.SUBGENOMES:
        root = summary["roots"][subgenome]
        assert root["status"] == "unresolved_outgroup_not_monophyletic"
        diagnostic = (
            run_dir
            / "trees"
            / "root"
            / subgenome
            / "diagnostic.json"
        )
        rooted = run_dir / "trees" / "root" / subgenome / "rooted.nwk"
        assert diagnostic.is_file()
        assert not rooted.exists()
        assert json.loads(diagnostic.read_text())["status"] == "outgroup_not_monophyletic"
        assert root["diagnostic"] == str(diagnostic)
        assert root["note"] == "diagnostic retained; no rooted tree was fabricated"

    done = json.loads((run_dir / "trees" / "done.json").read_text())
    assert done["status"] == "partial"
    assert done["unresolved_roots"] == list(v1t.SUBGENOMES)
    assert all(
        done["roots"][subgenome]["status"] == "unresolved_outgroup_not_monophyletic"
        for subgenome in v1t.SUBGENOMES
    )


@pytest.mark.skipif(
    not Path(v1t.DEFAULT_FASTTREE).is_file(),
    reason="FastTreeMP is not available at the default path",
)
def test_partial_unresolved_root_continues_and_exits_nonzero(
    tmp_path: Path,
    capsys: pytest.CaptureFixture[str],
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    monkeypatch.setenv("FAKE_4DTV_NONMONO", "A")
    run_dir, fake_fourdtv = _ready_run(tmp_path)
    assert v1t.main(_cli_args(run_dir, fake_fourdtv, execute=True)) == 1
    summary = json.loads(capsys.readouterr().out)
    assert summary["status"] == "partial"
    assert summary["failures"] == []
    assert summary["unresolved_roots"] == ["A"]

    root_a = summary["roots"]["A"]
    assert root_a["status"] == "unresolved_outgroup_not_monophyletic"
    diagnostic_a = run_dir / "trees" / "root" / "A" / "diagnostic.json"
    assert diagnostic_a.is_file()
    assert not (run_dir / "trees" / "root" / "A" / "rooted.nwk").exists()
    assert json.loads(diagnostic_a.read_text())["status"] == "outgroup_not_monophyletic"

    for subgenome in ("B", "D"):
        assert summary["roots"][subgenome]["status"] == "rooted"
        assert (
            run_dir / "trees" / "root" / subgenome / "rooted.nwk"
        ).is_file()

    done = json.loads((run_dir / "trees" / "done.json").read_text())
    assert done["schema"] == v1t.DONE_SCHEMA
    assert done["status"] == "partial"
    assert done["unresolved_roots"] == ["A"]
    assert done["roots"]["A"]["status"] == "unresolved_outgroup_not_monophyletic"
    assert done["roots"]["B"]["status"] == "rooted"
    assert done["roots"]["D"]["status"] == "rooted"


@pytest.mark.parametrize(
    "verification,needle",
    [
        (None, "no verification object"),
        ({}, "reread"),
        (
            {
                "reread": True,
                "partitions": True,
                "branch_lengths": True,
            },
            "support",
        ),
        (
            {
                "reread": True,
                "partitions": True,
                "branch_lengths": True,
                "support": False,
            },
            "support",
        ),
        (
            {
                "reread": True,
                "partitions": True,
                "branch_lengths": True,
                "support": 1,
            },
            "support",
        ),
        (
            {
                "reread": True,
                "partitions": True,
                "branch_lengths": True,
                "support": True,
                "extra": False,
            },
            "extra",
        ),
    ],
)
def test_root_verification_requires_explicit_true_flags(
    tmp_path: Path,
    verification: object,
    needle: str,
) -> None:
    outdir = tmp_path / "root"
    outdir.mkdir()
    _write_text(
        outdir / "rooted.nwk",
        "(" + ",".join(TREE["A"]) + ");\n",
    )
    qc: dict[str, object] = {
        "status": "ok",
        "tips": {"total": 4, "core": 2, "outgroup": 2},
    }
    if verification is not None:
        qc["verification"] = verification
    _write_text(outdir / "qc.json", json.dumps(qc, sort_keys=True) + "\n")
    group = v1t.SampleSet(
        core=CORE["A"],
        outgroup=OUTGROUP["A"],
        tree=TREE["A"],
    )
    with pytest.raises(v1t.RunFailure, match=needle):
        v1t._verify_root_outputs(outdir, TREE["A"], group)


def test_root_verification_accepts_all_four_explicit_true_flags(tmp_path: Path) -> None:
    outdir = tmp_path / "root"
    outdir.mkdir()
    _write_text(
        outdir / "rooted.nwk",
        "(" + ",".join(TREE["A"]) + ");\n",
    )
    verification = {key: True for key in v1t.ROOT_VERIFICATION_FLAGS}
    qc = {
        "status": "ok",
        "tips": {"total": 4, "core": 2, "outgroup": 2},
        "verification": verification,
    }
    _write_text(outdir / "qc.json", json.dumps(qc, sort_keys=True) + "\n")
    group = v1t.SampleSet(
        core=CORE["A"],
        outgroup=OUTGROUP["A"],
        tree=TREE["A"],
    )
    result = v1t._verify_root_outputs(outdir, TREE["A"], group)
    assert result["qc_payload"]["verification"] == verification


@pytest.mark.parametrize(
    "mem_gib,disk_gib,expected",
    [
        (600.0, 200.0, True),
        (599.999, 200.0, False),
        (600.0, 199.999, False),
    ],
)
def test_resource_admission_requires_memory_and_disk(
    tmp_path: Path,
    monkeypatch: pytest.MonkeyPatch,
    mem_gib: float,
    disk_gib: float,
    expected: bool,
) -> None:
    gib = 1024**3
    monkeypatch.setattr(v1t, "_mem_available_bytes", lambda: mem_gib * gib)
    monkeypatch.setattr(v1t, "_disk_free_bytes", lambda path: disk_gib * gib)
    monkeypatch.setattr(v1t.os, "getloadavg", lambda: (0.1, 0.1, 0.1))
    snapshot = v1t.resource_snapshot(
        600.0,
        0.75,
        disk_path=tmp_path,
        min_free_disk_gib=200.0,
    )
    assert snapshot["ok"] is expected
    assert snapshot["mem_ok"] is (mem_gib >= 600.0)
    assert snapshot["disk_ok"] is (disk_gib >= 200.0)
    assert snapshot["disk_path"] == str(tmp_path)
    assert snapshot["min_free_disk_gib"] == 200.0


def test_wait_for_admission_times_out_on_disk_not_memory(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    monkeypatch.setattr(v1t, "_mem_available_bytes", lambda: 1024**4)
    monkeypatch.setattr(v1t, "_disk_free_bytes", lambda path: 0)
    monkeypatch.setattr(v1t.os, "getloadavg", lambda: (0.1, 0.1, 0.1))
    result = v1t.wait_for_admission(
        min_memory_gib=600.0,
        max_load_per_cpu=0.75,
        disk_path=tmp_path,
        min_free_disk_gib=200.0,
        timeout=0,
        poll=0.1,
    )
    assert result["admission"] == "timeout"
    assert result["timed_out"] is True
    assert result["mem_ok"] is True
    assert result["disk_ok"] is False
    assert result["ok"] is False


@pytest.mark.skipif(
    not Path(v1t.DEFAULT_FASTTREE).is_file(),
    reason="FastTreeMP is not available at the default path",
)
def test_disk_admission_failure_stops_before_fourdtv(
    tmp_path: Path,
    capsys: pytest.CaptureFixture[str],
) -> None:
    run_dir, fake_fourdtv = _ready_run(tmp_path)
    assert (
        v1t.main(
            _cli_args(
                run_dir,
                fake_fourdtv,
                execute=True,
                min_free_disk_gib=1_000_000_000.0,
                admission_timeout=0.0,
            )
        )
        == 1
    )
    summary = json.loads(capsys.readouterr().out)
    assert summary["status"] == "failed"
    assert summary["admission_pre_fourdtv"]["admission"] == "timeout"
    assert summary["admission_pre_fourdtv"]["disk_ok"] is False
    assert summary["fourdtv"] is None
    assert summary["failures"][0]["stage"] == "admission_pre_fourdtv"
    assert not (run_dir / "fourdtv").exists()
    assert not (run_dir / "trees" / "done.json").exists()


def test_production_defaults_for_threads_admission_and_timeouts() -> None:
    args = v1t.build_parser().parse_args([])
    assert args.fasttree_threads == 4 == v1t.FASTTREE_THREADS
    assert args.min_memory_gib == 600.0
    assert args.min_free_disk_gib == 200.0
    assert args.admission_timeout == 24 * 60 * 60
    assert args.fourdtv_timeout == 48 * 60 * 60
    assert args.fasttree_timeout == 7 * 24 * 60 * 60
    assert args.root_timeout == 2 * 60 * 60
    v1t._check_settings(args)

    custom = v1t.build_parser().parse_args(
        [
            "--fourdtv-timeout",
            "123.5",
            "--fasttree-threads",
            "4",
            "--fasttree-timeout",
            "456",
            "--root-timeout",
            "789",
        ]
    )
    v1t._check_settings(custom)
    assert custom.fourdtv_timeout == 123.5
    assert custom.fasttree_threads == 4
    assert custom.fasttree_timeout == 456
    assert custom.root_timeout == 789
    env = v1t._subprocess_env(custom.fasttree_threads)
    assert env["OMP_NUM_THREADS"] == "4"
    assert env["OMP_THREAD_LIMIT"] == "4"
    assert env["OPENBLAS_NUM_THREADS"] == "1"
    assert env["MKL_NUM_THREADS"] == "1"


def test_current_filter_preflight_is_read_only_and_reported(
    tmp_path: Path,
    capsys: pytest.CaptureFixture[str],
) -> None:
    run_dir, fake_fourdtv = _ready_run(tmp_path)
    before = _tree_snapshot(run_dir)
    assert v1t.main(_cli_args(run_dir, fake_fourdtv, execute=False)) == 0
    report = json.loads(capsys.readouterr().out)
    assert report["status"] == "ok"
    assert report["filter_validation"]["ok"] is True
    validation = report["filter_validation"]
    assert validation["mode"] == "preflight-only --only-incomplete"
    assert "--preflight-only" in validation["command"]
    assert "--only-incomplete" in validation["command"]
    assert validation["command"].count("--execute") == 0
    assert validation["script"] == _filter_script_record()
    assert report["filter"]["filter_script"] == _filter_script_record()
    assert validation["validated_arms"] == [
        f"chr{number:03d}" for number in v1t.TREE_ARMS
    ]
    assert validation["arms_to_process"] == []
    assert validation["skip_validation"]["enabled"] is True
    assert _tree_snapshot(run_dir) == before
    assert not (run_dir / "trees").exists()
    assert not (run_dir / "fourdtv").exists()


@pytest.mark.parametrize(
    "target,expected_code",
    [
        ("output", "marker_output_changed"),
        ("input", "marker_inputs_mismatch"),
    ],
)
def test_filter_preflight_validates_complete_outputs_and_inputs(
    tmp_path: Path,
    capsys: pytest.CaptureFixture[str],
    target: str,
    expected_code: str,
) -> None:
    run_dir, fake_fourdtv = _ready_run(tmp_path)
    if target == "output":
        path = run_dir / "v1_phylo" / "chr001.plink2.pgen"
        before = path.stat()
        data = path.read_bytes()
        path.write_bytes(data[:-1] + bytes([data[-1] ^ 1]))
        os.utime(
            path,
            ns=(before.st_atime_ns, before.st_mtime_ns + 1_000_000_000),
        )
    else:
        path = (
            _filter_inputs(tmp_path)["main_dir"] / "chr001.plink2.psam"
        )
        path.write_text(
            path.read_text(encoding="utf-8") + "extra_sample\textra_sample\n",
            encoding="utf-8",
        )
    assert v1t.main(_cli_args(run_dir, fake_fourdtv, execute=False)) == 2
    report = json.loads(capsys.readouterr().out)
    assert report["status"] == "blocked"
    validation = report["filter_validation"]
    assert validation["ok"] is False
    assert expected_code in {
        issue.get("code") for issue in validation["issues"]
    }
    assert "filter_preflight_invalid" in {
        issue["code"] for issue in report["issues"]
    }
    assert not (run_dir / "trees").exists()
    assert not (run_dir / "fourdtv").exists()
