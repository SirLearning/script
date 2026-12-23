#!/usr/bin/env python
"""Thin all-sample V1_phylo filter entry for the new all-sample run.

The frozen ``scripts/v1_phylo_filter.py`` remains the implementation of the
per-arm filter.  The corrected sample authoring and panel contract lives in
``scripts/v1_phylo_all_samples.py``; this entry builds/validates that contract
read-only and supplies it to the frozen driver and every spawned worker.

* Every A/B/D arm keeps that group's full retained main_v1 PSAM panel, including
  the diploid outgroups.  The panel is the actual main_v1 PSAM minus the merged
  depth<1x, CS_mp_2018_8X and original-library wrong-ploidy records; records are
  never reassigned to another library.  Others keeps every retained record.
* The all-sample writer supplies the exact panel, tree, rooting and audit files.
  A/B/D tree lists equal their panels; rooting alone uses ingroup/outgroup.
* Site counts use the whole retained panel, including diploid outgroups and
  heterozygous genotypes: raw GT MAC >= 5, PopDep keep80, SNP-only/indel
  removal, fixed F=0.6 upper-tail P<1e-6 drop.  Old pvar INFO, extra MAF and LD
  filters are not used.

This entry never edits the frozen filter or the all-sample authoring script.  A
scoped runtime adapter installs the new panel paths, marker schemas, counts
labels, rule parameters and input fingerprints in the parent before any frozen
preflight, and in each spawned child before the frozen worker runs.  The
adapter is restored afterwards.

The sample bundle is expected under ``<run-dir>/samples``.  The filter's final
pfiles stay under ``<run-dir>/v1_phylo``.  ``--execute`` may author a missing
sample bundle first by strictly reusing the all-sample writer; it never
overwrites a partial or differing bundle.  This entry never reads or modifies
the historical 58run sample files or outputs, and ``--run-dir`` must name a new
``NNrun_v1_phylo_all`` directory.

Default is read-only preflight.  ``--prepare-samples`` writes only a fresh
sample bundle; ``--execute`` runs the selected/unfinished arms.
"""

from __future__ import annotations

import argparse
import contextlib
import json
import multiprocessing
import os
import re
import sys
import tempfile
from dataclasses import dataclass
from multiprocessing.connection import wait
from pathlib import Path
from typing import Any, Mapping

# Keep the Python process and every PLINK2 child within the same two-thread arm
# budget as the frozen filter.  Set these before importing pandas/scipy.
for _thread_env in (
    "OMP_NUM_THREADS",
    "OPENBLAS_NUM_THREADS",
    "MKL_NUM_THREADS",
    "NUMEXPR_NUM_THREADS",
    "VECLIB_MAXIMUM_THREADS",
):
    os.environ[_thread_env] = "1"
os.environ.setdefault("PYTHONDONTWRITEBYTECODE", "1")
os.environ.setdefault("NUMBA_DISABLE_JIT", "1")
os.environ.setdefault(
    "NUMBA_CACHE_DIR",
    str(Path(tempfile.gettempdir()) / "v1_phylo_all_filter_numba_cache"),
)
# Numba raises during the package import if its explicit cache root is missing.
# Keep even a read-only preflight independent of site-packages permissions.
Path(os.environ["NUMBA_CACHE_DIR"]).mkdir(parents=True, exist_ok=True)

sys.dont_write_bytecode = True

REPO_ROOT = Path(__file__).resolve().parents[1]
SRC_PYTHON = REPO_ROOT / "src" / "python"
for _path in (REPO_ROOT, SRC_PYTHON):
    if str(_path) not in sys.path:
        sys.path.insert(0, str(_path))

from scripts import v1_phylo_all_samples as v1as  # noqa: E402
from scripts import v1_phylo_filter as v1f  # noqa: E402
from scripts import v1_phylo_samples as v1s  # noqa: E402

ENTRY_PATH = Path(__file__).resolve()
REUSED_FILTER_PATH = Path(v1f.__file__).resolve()
REUSED_FILTER_SHA = v1s.sha256_file(REUSED_FILTER_PATH)
SAMPLE_GENERATOR_PATH = Path(v1as.__file__).resolve()
SAMPLE_GENERATOR_SHA = v1s.sha256_file(SAMPLE_GENERATOR_PATH)
SCRIPT_SHA = v1s.sha256_file(ENTRY_PATH)

DEFAULT_MAIN_DIR = v1f.DEFAULT_MAIN_DIR
DEFAULT_POPDEP_DIR = v1f.DEFAULT_POPDEP_DIR
DEFAULT_PLINK2 = v1f.DEFAULT_PLINK2
DEFAULT_TAXA_MAP = v1s.DEFAULT_TAXA_MAP
DEFAULT_GERMPLASM = v1s.DEFAULT_GERMPLASM

PANEL_RULE_VERSION = "v1_phylo_all.panel.v1"
SAMPLE_SCHEMA = "v1_phylo_all_samples.v1"
PREFLIGHT_SCHEMA = "v1_phylo_all_filter.preflight.v1"
SUCCESS_SCHEMA = "v1_phylo_all_filter.success.v1"
RUN_SCHEMA = "v1_phylo_all_filter.run.v1"
FAILURE_SCHEMA = "v1_phylo_all_filter.failure.v1"
PREPARE_SCHEMA = "v1_phylo_all_filter.prepare.v1"

NEW_RUN_RE = re.compile(r"^\d+run_v1_phylo_all$")
GROUP_ORDER = tuple(v1as.PANEL_NAMES)
GROUP_ARMS = {
    "A": tuple(v1f._arm_name(number) for number in v1f.A_ARMS),
    "B": tuple(v1f._arm_name(number) for number in v1f.B_ARMS),
    "D": tuple(v1f._arm_name(number) for number in v1f.D_ARMS),
    "Others": tuple(v1f._arm_name(number) for number in v1f.OTHER_ARMS),
}
SUBGROUP_ORDER = tuple(v1as.TREE_GROUPS)

# The frozen filter has private helpers; capture them once before the scoped
# adapter is installed.  These captured callables never see the patched names.
_BASE_RULE_PARAMS = dict(v1f._rule_params())
_BASE_INPUT_FINGERPRINT = v1f._input_fingerprint
_BASE_COUNTS_LABELS = v1f._counts_labels

INPUT_VALIDATION_POLICY = (
    "source pgen/pvar: metadata only (size,mtime_ns,device,inode); "
    "source psam, keep80 BED, all-sample panel/tree/ingroup/outgroup ID lists "
    "and all_samples/excluded audit TSVs via the sample manifest, samples "
    "manifest.json, samples SHA256SUMS, counts TSV, filter entry, all-sample "
    "authoring script and reused v1_phylo_filter.py: SHA-256; final "
    "pgen/pvar/psam: metadata only"
)


@dataclass(frozen=True)
class SamplePlan:
    """Deterministic sample files, manifest and expected file names."""

    files: dict[str, bytes]
    manifest: dict[str, Any]


class RunDirError(ValueError):
    """The supplied run directory is not an owned new all-sample run."""


class SampleBundleError(ValueError):
    """The run-local sample bundle is missing, partial or inconsistent."""


def _is_production_input(main_dir: Path, taxa_map: Path, germplasm: Path) -> bool:
    """Identify the production input trio whose expected counts are fixed."""

    return (
        main_dir.resolve() == DEFAULT_MAIN_DIR.resolve()
        and taxa_map.resolve() == DEFAULT_TAXA_MAP.resolve()
        and germplasm.resolve() == DEFAULT_GERMPLASM.resolve()
    )


def _new_rule_params() -> dict[str, Any]:
    """New all-sample contract recorded in every marker and checked on resume."""

    params = dict(_BASE_RULE_PARAMS)
    params.update(
        {
            "panel_rule_version": PANEL_RULE_VERSION,
            "filter_entry": "scripts/v1_phylo_all_filter.py",
            "reused_filter_sha256": REUSED_FILTER_SHA,
            "sample_generator": "scripts/v1_phylo_all_samples.py",
            "sample_generator_sha256": SAMPLE_GENERATOR_SHA,
            "sample_bundle_schema": SAMPLE_SCHEMA,
            "panel_sample_scope": "all retained main_v1 PSAM samples, including diploids",
            "site_threshold_scope": "all panel samples, including diploid outgroups",
            "retain_all_diploids": True,
            "no_library_reassignment": True,
            "old_58run_outputs_read": False,
            "sample_bundle_required": True,
        }
    )
    return params


def _new_counts_labels(arm: str, keep: v1f.KeepList) -> dict[str, Any]:
    labels = dict(_BASE_COUNTS_LABELS(arm, keep))
    labels.update(
        {
            "panel_rule_version": PANEL_RULE_VERSION,
            "sample_panel_file": Path(keep.path).name,
            "site_threshold_scope": "all_panel_samples_including_outgroups",
            "retain_all_diploids": "true",
            "old_58run_outputs_read": "false",
            "sample_bundle_schema": SAMPLE_SCHEMA,
            "sample_generator_sha256": SAMPLE_GENERATOR_SHA,
        }
    )
    return labels


def _new_input_fingerprint(
    layout: v1f.Layout, arm: str, keep: v1f.KeepList
) -> dict[str, Any]:
    fingerprint = dict(_BASE_INPUT_FINGERPRINT(layout, arm, keep))
    samples = Path(layout.run_dir) / "samples"
    fingerprint["sample_bundle"] = {
        "manifest": v1f._stat_fingerprint(samples / "manifest.json", with_sha=True),
        "sha256sums": v1f._stat_fingerprint(samples / "SHA256SUMS", with_sha=True),
        "panel_rule_version": PANEL_RULE_VERSION,
        "sample_bundle_schema": SAMPLE_SCHEMA,
        "sample_generator_sha256": SAMPLE_GENERATOR_SHA,
    }
    return fingerprint


def _new_keep_source_for_arm(number: int) -> str:
    return v1f.SUBGENOME_BY_ARM[number]


def _new_required_keep_sources(arms: list[str]) -> set[str]:
    return {
        _new_keep_source_for_arm(v1f._arm_number(arm))
        for arm in arms
    }


class _PanelSamplesDir:
    """Map the frozen driver's ``<label>.core.txt`` probes to new panel files."""

    def __init__(self, path: Path) -> None:
        self.path = Path(path)

    def __truediv__(self, key: str) -> Path:
        name = str(key)
        if name.endswith(".core.txt"):
            name = name[: -len(".core.txt")] + ".panel.txt"
        return self.path / name

    def __fspath__(self) -> str:
        return str(self.path)

    def __str__(self) -> str:
        return str(self.path)

    def is_dir(self) -> bool:
        return self.path.is_dir()


@contextlib.contextmanager
def _reused_filter_runtime():
    """Temporarily route frozen filter globals to the new all-sample contract."""

    names = (
        "__file__",
        "PREFLIGHT_SCHEMA",
        "SUCCESS_SCHEMA",
        "RUN_SCHEMA",
        "FAILURE_SCHEMA",
        "INPUT_VALIDATION_POLICY",
        "_rule_params",
        "_counts_labels",
        "_input_fingerprint",
        "_keep_source_for_arm",
        "_required_keep_sources",
    )
    saved = {name: getattr(v1f, name) for name in names}
    try:
        v1f.__file__ = str(ENTRY_PATH)
        v1f.PREFLIGHT_SCHEMA = PREFLIGHT_SCHEMA
        v1f.SUCCESS_SCHEMA = SUCCESS_SCHEMA
        v1f.RUN_SCHEMA = RUN_SCHEMA
        v1f.FAILURE_SCHEMA = FAILURE_SCHEMA
        v1f.INPUT_VALIDATION_POLICY = INPUT_VALIDATION_POLICY
        v1f._rule_params = _new_rule_params
        v1f._counts_labels = _new_counts_labels
        v1f._input_fingerprint = _new_input_fingerprint
        v1f._keep_source_for_arm = _new_keep_source_for_arm
        v1f._required_keep_sources = _new_required_keep_sources
        yield
    finally:
        for name, value in saved.items():
            setattr(v1f, name, value)


def _validate_run_dir(run_dir: Path, *, require_exists: bool) -> Path:
    if not run_dir.is_absolute():
        raise RunDirError("--run-dir must be an absolute path")
    if run_dir.is_symlink():
        raise RunDirError("--run-dir must not be a symlink")
    if run_dir.exists():
        if not run_dir.is_dir():
            raise RunDirError(f"--run-dir is not a directory: {run_dir}")
        resolved = run_dir.resolve(strict=True)
        if resolved != run_dir:
            raise RunDirError(f"--run-dir is not canonical: {run_dir} -> {resolved}")
        if resolved.stat().st_uid != os.getuid():
            raise RunDirError(
                f"--run-dir owner {resolved.stat().st_uid} != current uid {os.getuid()}"
            )
    else:
        resolved = run_dir.resolve(strict=False)
        if resolved != run_dir:
            raise RunDirError(f"--run-dir is not canonical: {run_dir} -> {resolved}")
        if require_exists:
            raise RunDirError(f"--run-dir is missing: {run_dir}")
    if not NEW_RUN_RE.fullmatch(run_dir.name):
        raise RunDirError(
            f"--run-dir must be named NNrun_v1_phylo_all: {run_dir.name!r}"
        )
    return run_dir


def _make_layout(
    *,
    run_dir: Path,
    main_dir: Path,
    popdep_dir: Path,
    plink2: Path,
) -> v1f.Layout:
    for option, path in (
        ("run-dir", run_dir),
        ("main-dir", main_dir),
        ("popdep-dir", popdep_dir),
        ("plink2", plink2),
    ):
        if not path.is_absolute():
            raise ValueError(f"--{option} must be an absolute path")
    out_dir = run_dir / "v1_phylo"
    return v1f.Layout(
        run_dir=run_dir,
        main_dir=main_dir,
        popdep_dir=popdep_dir,
        plink2=plink2,
        samples_dir=run_dir / "samples",
        out_dir=out_dir,
        audit_dir=out_dir / "audit",
        work_dir=run_dir / "v1_phylo_work",
    )


def build_sample_plan(
    *,
    run_dir: Path,
    main_dir: Path,
    taxa_map: Path,
    germplasm: Path,
) -> SamplePlan:
    """Build the corrected all-sample bundle in memory, without writing.

    The production input trio takes the fixed expected counts from the
    all-sample writer.  Synthetic test inputs use its self-consistency checks.
    A production-shaped input at another path is also checked against the fixed
    expected counts when its summary matches them.
    """

    arms = v1as.load_psam_arms(main_dir)
    coverage, records = v1s.load_inputs(taxa_map, germplasm)
    if _is_production_input(main_dir, taxa_map, germplasm):
        selection = v1as.build_selection(
            records, coverage, arms, expected=v1as.EXPECTED_ALL
        )
    else:
        selection = v1as.build_selection(records, coverage, arms)
        if selection.summary == v1as.EXPECTED_ALL:
            selection = v1as.build_selection(
                records, coverage, arms, expected=v1as.EXPECTED_ALL
            )
    files = v1as.build_output_plan(
        selection,
        run_dir=run_dir,
        main_v1=main_dir,
        taxa_map=taxa_map,
        germplasm=germplasm,
        script_path=SAMPLE_GENERATOR_PATH,
    )
    manifest = json.loads(files["manifest.json"].decode("utf-8"))
    return SamplePlan(files=files, manifest=manifest)


def _sample_bundle_state(samples_dir: Path, plan: SamplePlan) -> str:
    if not samples_dir.exists():
        return "absent"
    if samples_dir.is_symlink() or not samples_dir.is_dir():
        return "mixed"
    actual = {path.name for path in samples_dir.iterdir()}
    if not actual:
        return "absent"
    expected = set(plan.files)
    if actual != expected:
        return "mixed"
    for name in expected:
        path = samples_dir / name
        if path.is_symlink() or not path.is_file():
            return "mixed"
        if path.read_bytes() != plan.files[name]:
            return "mixed"
    return "exact"


def _write_sample_bundle(samples_dir: Path, plan: SamplePlan) -> bool:
    """Create samples/ and write the exact bundle only when it is absent."""

    if samples_dir.exists():
        if samples_dir.is_symlink() or not samples_dir.is_dir():
            raise SampleBundleError(f"samples path is not a plain directory: {samples_dir}")
        if any(samples_dir.iterdir()):
            raise SampleBundleError(
                f"samples directory is not empty; refusing to overwrite: {samples_dir}"
            )
    else:
        samples_dir.mkdir()
    for name in sorted(plan.files):
        target = samples_dir / name
        if target.exists() or target.is_symlink():
            raise SampleBundleError(f"refusing to overwrite existing sample file: {target}")
    for name in sorted(plan.files):
        target = samples_dir / name
        with target.open("xb") as handle:
            handle.write(plan.files[name])
    return True


def _sample_bundle_issues(
    samples_dir: Path, plan: SamplePlan | None
) -> list[dict[str, Any]]:
    if plan is None:
        return []
    issues: list[dict[str, Any]] = []

    def add(code: str, message: str) -> None:
        issues.append({"arm": None, "code": code, "message": message})

    if not samples_dir.exists():
        add("sample_bundle_dir_missing", f"sample bundle directory missing: {samples_dir}")
        return issues
    if samples_dir.is_symlink() or not samples_dir.is_dir():
        add("sample_bundle_dir_invalid", f"sample bundle path is not a plain directory: {samples_dir}")
        return issues
    actual = {path.name for path in samples_dir.iterdir()}
    expected = set(plan.files)
    for name in sorted(expected - actual):
        add("sample_file_missing", f"sample bundle file missing: {samples_dir / name}")
    for name in sorted(actual - expected):
        add("sample_file_unexpected", f"unexpected file in sample bundle: {samples_dir / name}")
    for name in sorted(expected & actual):
        path = samples_dir / name
        if path.is_symlink() or not path.is_file():
            add("sample_file_invalid", f"sample bundle entry is not a plain file: {path}")
            continue
        if path.read_bytes() != plan.files[name]:
            add("sample_file_mismatch", f"sample bundle file differs from current inputs: {path}")
    return issues


def _sample_report(plan: SamplePlan, *, run_dir: Path, written: bool) -> dict[str, Any]:
    manifest_bytes = plan.files["manifest.json"]
    manifest = plan.manifest
    return {
        "schema": PREPARE_SCHEMA,
        "mode": "prepare-samples",
        "status": "ok",
        "run_dir": str(run_dir),
        "output_dir": str(run_dir / "samples"),
        "samples_written": written,
        "sample_bundle_schema": manifest["schema"],
        "counts": manifest["counts"],
        "checks": manifest["checks"],
        "manifest": {
            "path": str(run_dir / "samples" / "manifest.json"),
            "sha256": v1s.sha256_bytes(manifest_bytes),
        },
        "outputs": {
            name: {"bytes": len(content), "sha256": v1s.sha256_bytes(content)}
            for name, content in sorted(plan.files.items())
        },
        "script": {"path": str(ENTRY_PATH), "sha256": SCRIPT_SHA},
        "reused_filter": {
            "path": str(REUSED_FILTER_PATH),
            "sha256": REUSED_FILTER_SHA,
        },
        "sample_generator": {
            "path": str(SAMPLE_GENERATOR_PATH),
            "sha256": SAMPLE_GENERATOR_SHA,
        },
    }


def _normalize_base_issues(issues: list[dict[str, Any]]) -> list[dict[str, Any]]:
    normalized: list[dict[str, Any]] = []
    for issue in issues:
        code = issue.get("code")
        message = str(issue.get("message", ""))
        if code == "ab_core_lists_differ":
            # New A and B panels intentionally differ: A has einkorn+urartu and
            # B has S_, while Others has all three groups.
            continue
        if code == "core_file_missing":
            normalized.append(
                {
                    **issue,
                    "code": "sample_panel_missing",
                    "message": message.replace("core list", "sample panel list"),
                }
            )
            continue
        if code == "core_file_invalid":
            normalized.append(
                {
                    **issue,
                    "code": "sample_panel_invalid",
                    "message": message.replace("core", "panel"),
                }
            )
            continue
        if code == "keep_ids_missing_in_source":
            normalized.append(
                {
                    **issue,
                    "code": "panel_ids_missing_in_source",
                    "message": message.replace("core IDs", "panel IDs"),
                }
            )
            continue
        if code == "samples_dir_missing":
            normalized.append(
                {
                    **issue,
                    "code": "sample_bundle_dir_missing",
                    "message": message.replace("core-list directory", "sample-panel directory"),
                }
            )
            continue
        normalized.append(issue)
    return normalized


def _run_preflight(
    layout: v1f.Layout,
    settings: v1f.Settings,
    arms_raw: str,
    *,
    script_sha: str,
    plan: SamplePlan | None,
    plan_error: str | None,
    sample_issues: list[dict[str, Any]],
) -> tuple[dict[str, Any], bool]:
    preflight_layout = v1f.Layout(
        run_dir=layout.run_dir,
        main_dir=layout.main_dir,
        popdep_dir=layout.popdep_dir,
        plink2=layout.plink2,
        samples_dir=_PanelSamplesDir(layout.samples_dir),
        out_dir=layout.out_dir,
        audit_dir=layout.audit_dir,
        work_dir=layout.work_dir,
    )
    with _reused_filter_runtime():
        report = v1f.preflight(
            preflight_layout, settings, arms_raw, script_sha=script_sha
        )

    issues = _normalize_base_issues(report.get("issues", []))
    if plan_error:
        issues.insert(
            0,
            {
                "arm": None,
                "code": "sample_plan_failed",
                "message": plan_error,
            },
        )
    issues.extend(sample_issues)
    report["issues"] = issues
    report["status"] = "blocked" if issues else "ok"
    report["schema"] = PREFLIGHT_SCHEMA
    report["filter_entry"] = {
        "path": str(ENTRY_PATH),
        "sha256": script_sha,
    }
    report["implementation"] = {
        "reused_filter": {
            "path": str(REUSED_FILTER_PATH),
            "sha256": REUSED_FILTER_SHA,
        },
        "sample_generator": {
            "path": str(SAMPLE_GENERATOR_PATH),
            "sha256": SAMPLE_GENERATOR_SHA,
        },
    }
    report["sample_plan_error"] = plan_error
    report["old_58run_outputs_read"] = False
    if plan is not None:
        manifest = plan.manifest
        manifest_bytes = plan.files["manifest.json"]
        report["sample_bundle"] = {
            "samples_dir": str(layout.samples_dir),
            "expected_files": sorted(plan.files),
            "schema": manifest["schema"],
            "manifest": {
                "path": str(layout.samples_dir / "manifest.json"),
                "sha256": v1s.sha256_bytes(manifest_bytes),
            },
            "counts": manifest["counts"],
            "checks": manifest["checks"],
            "source_psam_count": len(manifest["inputs"]["main_v1"]["psams"]),
            "sample_generator": manifest["script"],
            "panel_rule_version": PANEL_RULE_VERSION,
        }
    else:
        report["sample_bundle"] = None
    skip = report.get("skip_validation")
    if isinstance(skip, dict):
        skip["sha256_checked"] = [
            "source psam",
            "keep80 bed.gz",
            "all-sample panel/tree/ingroup/outgroup ID lists and audit TSVs",
            "samples manifest.json",
            "samples SHA256SUMS",
            "counts TSV",
            "filter entry script",
            "all-sample authoring script",
            "reused v1_phylo_filter.py",
        ]
        skip["metadata_checked"] = [
            "source pgen",
            "source pvar",
            "source psam",
            "keep80 bed.gz",
            "samples manifest.json",
            "samples SHA256SUMS",
            "final pgen",
            "final pvar",
            "final psam",
            "counts TSV",
        ]
        skip["large_input_hash_policy"] = INPUT_VALIDATION_POLICY
    return report, report["status"] == "ok"


def _execute_arms_in_processes(
    layout: v1f.Layout,
    settings: v1f.Settings,
    arms: list[str],
    keep_by_label: Mapping[str, v1f.KeepList],
    script_sha: str,
) -> list[dict[str, Any]]:
    results: list[dict[str, Any]] = []
    max_workers = min(settings.jobs, len(arms), v1f.MAX_JOBS)
    pending = list(arms)
    active: dict[str, tuple[multiprocessing.Process, Path]] = {}
    context = multiprocessing.get_context("spawn")
    with tempfile.TemporaryDirectory(
        prefix="v1_phylo_all_worker.",
        dir=str(layout.work_dir),
    ) as worker_root_text:
        worker_root = Path(worker_root_text)
        try:
            while pending or active:
                while pending and len(active) < max_workers:
                    arm = pending.pop(0)
                    label = _new_keep_source_for_arm(v1f._arm_number(arm))
                    keep = keep_by_label.get(label)
                    if keep is None:
                        raise v1f.InputError(f"sample panel unavailable for {arm}")
                    payload_path = worker_root / f"{arm}.payload.json"
                    result_path = worker_root / f"{arm}.result.json"
                    v1f._write_json_exclusive(
                        payload_path,
                        v1f._worker_payload(layout, settings, arm, keep, script_sha),
                    )
                    print(
                        f"[v1_phylo_all_filter] start {arm}",
                        file=sys.stderr,
                        flush=True,
                    )
                    process = context.Process(
                        target=_worker_entry,
                        args=(str(payload_path), str(result_path)),
                        name=f"v1_phylo_all_{arm}",
                    )
                    process.start()
                    active[arm] = (process, result_path)
                if not active:
                    break
                ready = wait([process.sentinel for process, _ in active.values()])
                for arm, (process, result_path) in list(active.items()):
                    if process.sentinel not in ready:
                        continue
                    process.join()
                    if process.exitcode == 0 and result_path.is_file():
                        result = json.loads(result_path.read_text(encoding="utf-8"))
                        if not isinstance(result, dict) or result.get("arm") != arm:
                            result = {
                                "arm": arm,
                                "status": "failed",
                                "stage": "unhandled",
                                "error": "worker result is invalid or for another arm",
                            }
                    else:
                        result = {
                            "arm": arm,
                            "status": "failed",
                            "stage": "unhandled",
                            "error": (
                                "worker process exited with code "
                                f"{process.exitcode} without a valid result"
                            ),
                        }
                    results.append(result)
                    print(
                        f"[v1_phylo_all_filter] done {arm}: {result['status']}",
                        file=sys.stderr,
                        flush=True,
                    )
                    del active[arm]
        finally:
            for process, _ in active.values():
                if process.is_alive():
                    process.terminate()
            for process, _ in active.values():
                process.join()
    return results


def _worker_entry(payload_path: str, result_path: str) -> None:
    """Spawned child entry: reinstall the new contract, then use frozen code."""

    with _reused_filter_runtime():
        v1f._worker_entry(payload_path, result_path)


def _execute(
    layout: v1f.Layout,
    settings: v1f.Settings,
    preflight_report: dict[str, Any],
    *,
    script_sha: str,
    samples_prepared: bool,
) -> dict[str, Any]:
    arms = preflight_report["arms_to_process"]
    target_arms = preflight_report["target_arms"]
    skipped_complete = preflight_report["skipped_complete_arms"]
    if not arms:
        return {
            "schema": RUN_SCHEMA,
            "status": "ok",
            "mode": "execute",
            "run_dir": str(layout.run_dir),
            "out_dir": str(layout.out_dir),
            "target_arms": target_arms,
            "processed": [],
            "skipped_complete_arms": skipped_complete,
            "results": [],
            "counts": {"succeeded": 0, "empty": 0, "failed": 0},
            "sample_bundle": {
                "manifest": {
                    "path": str(layout.samples_dir / "manifest.json"),
                    "sha256": v1s.sha256_file(layout.samples_dir / "manifest.json"),
                }
            },
            "samples_prepared_before_execution": samples_prepared,
            "driver_pid": os.getpid(),
            "script": {"path": str(ENTRY_PATH), "sha256": script_sha},
        }

    layout.out_dir.mkdir(parents=True, exist_ok=True)
    layout.audit_dir.mkdir(parents=True, exist_ok=True)
    layout.work_dir.mkdir(parents=True, exist_ok=True)
    if settings.nice:
        os.nice(settings.nice)

    keep_lists: dict[str, v1f.KeepList] = {}
    for label in sorted(_new_required_keep_sources(arms)):
        path = layout.samples_dir / f"{label}.panel.txt"
        keep_lists[label] = v1f.KeepList(
            label=label,
            path=path,
            ids=v1f._read_keep_ids(path),
            sha256=v1f._sha256_file(path),
        )

    print(
        f"[v1_phylo_all_filter] executing {len(arms)} arm(s), jobs={settings.jobs}, "
        f"threads={settings.threads}, nice={settings.nice}",
        file=sys.stderr,
        flush=True,
    )
    results = _execute_arms_in_processes(
        layout, settings, arms, keep_lists, script_sha
    )
    results.sort(key=lambda item: item["arm"])
    failed = [item for item in results if item["status"] == "failed"]
    return {
        "schema": RUN_SCHEMA,
        "status": "failed" if failed else "ok",
        "mode": "execute",
        "run_dir": str(layout.run_dir),
        "out_dir": str(layout.out_dir),
        "target_arms": target_arms,
        "processed": arms,
        "skipped_complete_arms": skipped_complete,
        "results": results,
        "counts": {
            "succeeded": sum(item["status"] == "succeeded" for item in results),
            "empty": sum(item["status"] == "empty" for item in results),
            "failed": len(failed),
        },
        "sample_bundle": {
            "manifest": {
                "path": str(layout.samples_dir / "manifest.json"),
                "sha256": v1s.sha256_file(layout.samples_dir / "manifest.json"),
            }
        },
        "samples_prepared_before_execution": samples_prepared,
        "driver_pid": os.getpid(),
        "script": {"path": str(ENTRY_PATH), "sha256": script_sha},
    }


def _print_pretty(payload: dict[str, Any]) -> None:
    json.dump(payload, sys.stdout, indent=2, sort_keys=True, ensure_ascii=False)
    sys.stdout.write("\n")


def _build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--run-dir",
        required=True,
        type=Path,
        help="Absolute new NNrun_v1_phylo_all directory; samples/ and v1_phylo/ live here.",
    )
    parser.add_argument("--main-dir", type=Path, default=DEFAULT_MAIN_DIR)
    parser.add_argument("--popdep-dir", type=Path, default=DEFAULT_POPDEP_DIR)
    parser.add_argument("--plink2", type=Path, default=DEFAULT_PLINK2)
    parser.add_argument("--taxa-map", type=Path, default=DEFAULT_TAXA_MAP)
    parser.add_argument("--germplasm", type=Path, default=DEFAULT_GERMPLASM)
    parser.add_argument(
        "--arms",
        default="all",
        help="'all' (42 A/B/D arms plus Others with a keep80 BED) or chrNNN[,chrNNN...]",
    )
    parser.add_argument(
        "--only-incomplete",
        action="store_true",
        help="skip complete arms after full new-contract validation",
    )
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument(
        "--prepare-samples",
        action="store_true",
        help="write/validate only the new samples bundle (no filtering)",
    )
    mode.add_argument(
        "--execute",
        action="store_true",
        help="prepare missing samples if needed, preflight, then write filtered pfiles",
    )
    mode.add_argument(
        "--preflight-only",
        action="store_true",
        help="explicit read-only preflight",
    )
    parser.add_argument(
        "--jobs",
        type=int,
        default=1,
        help=f"1..{v1f.MAX_JOBS}; tests use a two-core budget",
    )
    parser.add_argument(
        "--threads",
        type=int,
        default=v1f.DEFAULT_THREADS,
        help=f"1..{v1f.MAX_THREADS}",
    )
    parser.add_argument("--nice", type=int, default=v1f.DEFAULT_NICE)
    parser.add_argument("--memory-mb", type=int, default=v1f.DEFAULT_MEMORY_MB)
    return parser


def _prepare_if_absent(
    *,
    run_dir: Path,
    samples_dir: Path,
    plan: SamplePlan,
) -> bool:
    """Write only when the run is still in the fresh sample-authoring state."""

    state = _sample_bundle_state(samples_dir, plan)
    if state == "exact":
        return False
    if state == "absent":
        # This is the all-sample writer's freshness rule: no v1_phylo/ or any
        # other entry may exist unless samples/ itself is the only empty entry.
        v1as.validate_run_dir(run_dir)
        return _write_sample_bundle(samples_dir, plan)
    raise SampleBundleError(
        "sample directory is partial or differs; refusing to overwrite: "
        f"{samples_dir}"
    )


def main(argv: list[str] | None = None) -> int:
    parser = _build_parser()
    args = parser.parse_args(argv)
    try:
        v1f._run_limits(args.jobs, args.threads, args.nice, args.memory_mb)
        require_run_dir = args.prepare_samples or args.execute
        run_dir = _validate_run_dir(args.run_dir, require_exists=require_run_dir)
        layout = _make_layout(
            run_dir=run_dir,
            main_dir=args.main_dir,
            popdep_dir=args.popdep_dir,
            plink2=args.plink2,
        )
        for option, path in (
            ("taxa-map", args.taxa_map),
            ("germplasm", args.germplasm),
        ):
            if not path.is_absolute():
                raise ValueError(f"--{option} must be an absolute path")
        script_sha = v1s.sha256_file(ENTRY_PATH)
        settings = v1f.Settings(
            jobs=args.jobs,
            threads=args.threads,
            nice=args.nice,
            memory_mb=args.memory_mb,
            only_incomplete=args.only_incomplete,
        )
    except (OSError, ValueError, v1f.InputError) as exc:
        print(f"v1_phylo_all_filter: {exc}", file=sys.stderr)
        return 2

    plan: SamplePlan | None
    plan_error: str | None
    try:
        plan = build_sample_plan(
            run_dir=run_dir,
            main_dir=args.main_dir,
            taxa_map=args.taxa_map,
            germplasm=args.germplasm,
        )
        plan_error = None
    except Exception as exc:  # report an input failure as a blocked preflight
        plan = None
        plan_error = f"{type(exc).__name__}: {exc}"

    samples_prepared = False
    if args.prepare_samples:
        if plan is None:
            print(f"v1_phylo_all_filter: sample plan failed: {plan_error}", file=sys.stderr)
            return 2
        try:
            samples_prepared = _prepare_if_absent(
                run_dir=run_dir,
                samples_dir=layout.samples_dir,
                plan=plan,
            )
        except (OSError, SampleBundleError, ValueError) as exc:
            print(f"v1_phylo_all_filter: sample preparation failed: {exc}", file=sys.stderr)
            return 2
        _print_pretty(
            _sample_report(plan, run_dir=run_dir, written=samples_prepared)
        )
        return 0

    if args.execute and plan is not None:
        try:
            samples_prepared = _prepare_if_absent(
                run_dir=run_dir,
                samples_dir=layout.samples_dir,
                plan=plan,
            )
        except (OSError, SampleBundleError, ValueError) as exc:
            print(f"v1_phylo_all_filter: sample preparation failed: {exc}", file=sys.stderr)
            return 2

    sample_issues = _sample_bundle_issues(layout.samples_dir, plan)
    try:
        report, _ok = _run_preflight(
            layout,
            settings,
            args.arms,
            script_sha=script_sha,
            plan=plan,
            plan_error=plan_error,
            sample_issues=sample_issues,
        )
    except (OSError, ValueError, v1f.InputError) as exc:
        print(f"v1_phylo_all_filter: {exc}", file=sys.stderr)
        return 2

    if not args.execute or report["status"] != "ok":
        _print_pretty(report)
        return 0 if report["status"] == "ok" else 2

    try:
        run_report = _execute(
            layout,
            settings,
            report,
            script_sha=script_sha,
            samples_prepared=samples_prepared,
        )
    except (OSError, ValueError, v1f.InputError) as exc:
        print(f"v1_phylo_all_filter: execution setup failed: {exc}", file=sys.stderr)
        return 2
    _print_pretty(run_report)
    return 0 if run_report["status"] == "ok" else 1


if __name__ == "__main__":
    raise SystemExit(main())
