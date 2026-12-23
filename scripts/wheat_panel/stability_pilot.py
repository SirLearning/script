#!/usr/bin/env python3
"""R84 stability-pilot input builder, verifier, and first-probe interface.

Build only the frozen chr1A/chr1D shared-marker pilot inputs for the 24
pre-registered ChromoPainter combinations.  The build and check actions never
launch ChromoPainter.  The run-first action is a dry preflight by default and
requires both an explicit first-combination ID and --execute to launch the
single-core, serial first resource probe.  It never expands to the other 23
combinations.

The implementation reuses stability_inputs.py for marker/phase/role/rec/gate
checks and predictive_grid_official.py for the frozen 25-string official argv,
17g parameter formatting, stdout parsing, and 11xN chunkcounts parsing.
"""

from __future__ import annotations

import argparse
import bisect
import csv
import hashlib
import json
import math
import os
import re
import shlex
import shutil
import stat
import subprocess
import sys
import time
from dataclasses import asdict
from pathlib import Path
from typing import Any, Mapping, Sequence

import predictive_grid_official as official
import stability_inputs as si

Refusal = official.Refusal

ROOT = Path("/data/home/tusr1/01projects/vmap4/22popstruct.genome")
RUN_DIR = ROOT / "56run_wheat_cp_stability"
PILOT_ROOT = RUN_DIR / "pilot_v1"
PLAN = RUN_DIR / "PILOT_PLAN.md"
ADDENDUM = RUN_DIR / "PILOT_ADDENDUM.md"
AUDIT_V3 = RUN_DIR / "audit_v3"
AUDIT_SUMMARY = AUDIT_V3 / "inputs_summary.json"
AUDIT_TSV = AUDIT_V3 / "inputs_audit.tsv"
TRAIN_V1 = si.TRAIN_V1
TRAINING_MANIFEST = TRAIN_V1 / "training_export_v1.json"
FREEZE = TRAIN_V1 / "freeze.json"
ROOT51 = si.ROOT51
MAP_PLAN = ROOT51 / "map_window_plan_v2.json"
MAPS = {chrom: ROOT51 / "maps" / f"{chrom}.map" for chrom in ("chr1A", "chr1D")}
TRAIN_SUMMARIES = {
    chrom: TRAIN_V1 / f"training_{chrom}" / "summary.json"
    for chrom in ("chr1A", "chr1D")
}
CP_BIN = (
    ROOT
    / "44run_finescale_ibd_pilot"
    / "finestructure_official_8b30759"
    / "build"
    / "fs"
)
TIME_BIN = Path(official.TIME_BIN)
STABILITY_IMPL = Path(si.__file__).resolve()
OFFICIAL_IMPL = Path(official.__file__).resolve()
MULTICHROM_IMPL = Path(__file__).resolve().parent / "multichrom_cp_prepare.py"

PLAN_SHA = "08a91894d7126d29f9a423f784b4f145c375367c61af5a2327786c09de234205"
ADDENDUM_SHA = "17e00848897ba440767d3dd2288d362ef9dd8a839a21f6f4aeffaed211585c5c"
AUDIT_SUMMARY_SHA = "4fe4d1bd00d54f34ed645cc17fa0fa92cd1fcf41836f6972e0e033fd9a6e0cc9"
AUDIT_TSV_SHA = "3944e45cf520b225e265acb8203fb41f80767a416080ac0b0cdec1e0190c461d"
FREEZE_SHA = "974e9e8a1706fe5876d4721d2fdcb0a180121999048afe5d0fb7af8bf3ddf948"
MAP_PLAN_SHA = "b590e1512033290b8715d29057b3f2e9688c307b3d5d18415f5d3744af4b997d"
MAP_SHA = {
    "chr1A": "d3a0034d8fffed017754b6bf816e4963af0a61857da95763e1d747ee047f1bde",
    "chr1D": "b2e4859eb7daf91b6e3bc87eea46a60ec7c4f89cae96311520fd0ce4a40ba54e",
}
TRAIN_SUMMARY_SHA = {
    "chr1A": "33afbc4d2786c3a34673442c5f6239f6c894a9d31534b45a4dd1330887c276b4",
    "chr1D": "cea13d22c56eebe8923144ef3683f6e157ec73ceef53cf1c9da158aa051ed11e",
}
STABILITY_IMPL_SHA = "9fffee24a49ee39ef6e554e6aec192db4175bd1f3813fc49c162aa5b41ecf5ad"
OFFICIAL_IMPL_SHA = "90ce8b3a22cb89d8c5b1e81c5cf4d858aabdd842f5a69ee74a5ac5f30eeded7c"
MULTICHROM_IMPL_SHA = "3b170561fe114ee5c9fb002f1123b57b81dd25c22742a1ef9460dc7471970a99"
FS_SHA = official.EXPECTED_CP_SHA256
TIME_SHA = "3b11dec50514a8473e9f6efa7a34d584d0657538c09988f61b72d38ad4991a10"

WINDOW_SPECS = {
    "chr1A": {
        "start_bp": 564_138_903,
        "end_bp": 580_094_227,
        "map_anchors": 280,
        "source_markers": {"lr24": 12_843, "lr23_transfer": 12_908},
        "shared_markers": {"full": 12_684, "odd": 6_342, "even": 6_342},
        "phase_identity_values": 862_512,
    },
    "chr1D": {
        "start_bp": 434_269_714,
        "end_bp": 444_777_596,
        "map_anchors": 112,
        "source_markers": {"lr24": 2_527, "lr23_transfer": 2_486},
        "shared_markers": {"full": 2_429, "odd": 1_215, "even": 1_214},
        "phase_identity_values": 165_172,
    },
}
PANELS = ("lr24", "lr23_transfer")
DENSITIES = ("full", "odd", "even")
PARAMS = ((100.0, 0.01), (1000.0, 0.001))
FIRST_COMBINATION_ID = "chr1A:lr24:full:100:0.01"
EXPECTED_LR24_DONORS = [
    "ABD_0339", "ABD_0058", "ABD_0085_0219_P1845A", "JZ145", "ABD_1115",
    "JZ101", "ABD_0162", "ABD_0194", "ABD_0878", "SAMEA10943998",
    "SAMEA10944077", "JZ130", "SAMEA10944093", "ABD_0875", "SAMEA10944390",
    "ABD_0636_P1362A", "SAMEA10944075", "ABD_0241", "ABD_0624_P1507A",
    "ABD_0881", "SAMEA10943955", "ABD_0103_P1784A", "ABD_0110_P1833A",
    "ABD_0778",
]
EXPECTED_RECIPIENTS = [
    "ABD_0095_0239_P1288A", "SAMEA10943974", "ABD_0181", "ABD_0625_P1390A",
    "ABD_0306", "ABD_0882", "SAMEA10943965", "ABD_0334", "SAMEA10944089",
    "SAMEA10944665", "ABD_0353_P1984A",
]
EXPECTED_MIN_RATE_TEXT = {
    ("chr1A", "full"): "4.774386752615101e-10",
    ("chr1A", "odd"): "4.7743885421301388e-10",
    ("chr1A", "even"): "4.7743885526566976e-10",
    ("chr1D", "full"): "3.9322088696280842e-10",
    ("chr1D", "odd"): "3.9322088696280842e-10",
    ("chr1D", "even"): "3.9322088696280842e-10",
}
EXPECTED_CALLABILITY = {
    ("chr1A", "full"): (12_590, 10_538, 12_303, 12_591, 12_448, 12_327,
                        11_306, 12_197, 10_695, 11_858, 12_528),
    ("chr1A", "odd"): (6_298, 5_290, 6_142, 6_297, 6_216, 6_166, 5_679,
                       6_101, 5_304, 5_908, 6_261),
    ("chr1A", "even"): (6_292, 5_248, 6_161, 6_294, 6_232, 6_161, 5_627,
                        6_096, 5_391, 5_950, 6_267),
    ("chr1D", "full"): (2_428, 2_032, 2_388, 2_404, 2_397, 2_377, 2_174,
                        2_374, 2_092, 2_269, 2_408),
    ("chr1D", "odd"): (1_214, 1_017, 1_195, 1_204, 1_200, 1_192, 1_088,
                       1_190, 1_052, 1_127, 1_205),
    ("chr1D", "even"): (1_214, 1_015, 1_193, 1_200, 1_197, 1_185, 1_086,
                        1_184, 1_040, 1_142, 1_203),
}


def _abs(path: Path) -> Path:
    return Path(os.path.abspath(path))


def _sha_text(text: str) -> str:
    return hashlib.sha256(text.encode()).hexdigest()


def _json_text(obj: Any) -> str:
    return json.dumps(obj, indent=2, sort_keys=True, allow_nan=False) + "\n"


def _mode_text(st: os.stat_result) -> str:
    return f"{stat.S_IMODE(st.st_mode):04o}"


def _assert_real_file(path: Path, label: str) -> None:
    path = _abs(path)
    si._assert_no_symlink_components(path)
    if path.is_symlink() or not path.is_file() or path.resolve() != path:
        raise Refusal(f"{label} is not a real regular file: {path}")


def _source_entry(
    path: Path,
    expected: str | None,
    role: str,
    *,
    allow_root: bool = False,
) -> dict[str, Any]:
    path = _abs(path)
    _assert_real_file(path, role)
    st = path.lstat()
    uid = os.getuid()
    if st.st_uid != uid and not (allow_root and st.st_uid == 0):
        raise Refusal(f"{role} owner is not current user: {path}")
    actual = si.sha256_file(path)
    if expected is not None and actual != expected:
        raise Refusal(f"{role} SHA-256 changed: {path}")
    return {
        "path": str(path),
        "role": role,
        "sha256": actual,
        "bytes": st.st_size,
        "mode": _mode_text(st),
        "uid": st.st_uid,
        "gid": st.st_gid,
    }


def _check_run_root(run_root: Path) -> dict[str, Any]:
    run_root = _abs(run_root)
    si._assert_no_symlink_components(run_root)
    if run_root.is_symlink() or not run_root.is_dir() or run_root.resolve() != run_root:
        raise Refusal(f"Run root is not a real directory: {run_root}")
    st = run_root.lstat()
    if st.st_uid != os.getuid():
        raise Refusal(f"Run root owner is not current user: {run_root}")
    for child in (run_root / "audit_v3",):
        si._assert_no_symlink_components(child)
        if child.is_symlink() or not child.is_dir() or child.resolve() != child:
            raise Refusal(f"Audit directory is not real: {child}")
        if child.lstat().st_uid != os.getuid():
            raise Refusal(f"Audit directory owner is not current user: {child}")
    return {
        "path": str(run_root),
        "mode": _mode_text(st),
        "uid": st.st_uid,
        "gid": st.st_gid,
    }


def _validate_fresh_pilot_root(pilot_root: Path, run_root: Path) -> Path:
    run_root = _check_run_root(run_root)["path"]
    pilot_root = _abs(pilot_root)
    si._assert_no_symlink_components(pilot_root)
    if Path(run_root) / "pilot_v1" != pilot_root:
        raise Refusal(f"Pilot root must be exactly {(Path(run_root) / 'pilot_v1')}")
    if pilot_root.exists() or pilot_root.is_symlink():
        raise FileExistsError(pilot_root)
    return pilot_root


def _validate_existing_pilot_root(pilot_root: Path, run_root: Path) -> Path:
    run_root_path = _check_run_root(run_root)["path"]
    pilot_root = _abs(pilot_root)
    si._assert_no_symlink_components(pilot_root)
    if Path(run_root_path) / "pilot_v1" != pilot_root:
        raise Refusal(f"Pilot root must be exactly {(Path(run_root_path) / 'pilot_v1')}")
    if pilot_root.is_symlink() or not pilot_root.is_dir() or pilot_root.resolve() != pilot_root:
        raise Refusal(f"Pilot root is not a real directory: {pilot_root}")
    st = pilot_root.lstat()
    if st.st_uid != os.getuid() or stat.S_IMODE(st.st_mode) != 0o700:
        raise Refusal(f"Pilot root owner or mode differs: {pilot_root}")
    return pilot_root


def _ensure_dir(path: Path) -> None:
    path = _abs(path)
    si._assert_no_symlink_components(path)
    if path.is_symlink() or not path.is_dir() or path.resolve() != path:
        raise Refusal(f"Not a real directory: {path}")
    st = path.lstat()
    if st.st_uid != os.getuid() or stat.S_IMODE(st.st_mode) != 0o700:
        raise Refusal(f"Directory owner or mode differs: {path}")


def _make_dir(path: Path) -> None:
    path = _abs(path)
    si._assert_no_symlink_components(path)
    if path.exists() or path.is_symlink():
        _ensure_dir(path)
        return
    _make_dir(path.parent)
    si._assert_no_symlink_components(path)
    path.mkdir(mode=0o700)
    os.chmod(path, 0o700)
    _ensure_dir(path)


def _write_exclusive(path: Path, text: str) -> None:
    path = _abs(path)
    si._assert_no_symlink_components(path)
    if path.exists() or path.is_symlink():
        raise FileExistsError(path)
    fd = os.open(
        path,
        os.O_WRONLY | os.O_CREAT | os.O_EXCL | os.O_NOFOLLOW,
        0o600,
    )
    try:
        os.fchmod(fd, 0o600)
        data = text.encode()
        view = memoryview(data)
        while view:
            written = os.write(fd, view)
            if written <= 0:
                raise OSError(f"Short write: {path}")
            view = view[written:]
    finally:
        os.close(fd)


def _check_output_file(path: Path) -> None:
    path = _abs(path)
    si._assert_no_symlink_components(path)
    if path.is_symlink() or not path.is_file() or path.resolve() != path:
        raise Refusal(f"Generated file is not real: {path}")
    st = path.lstat()
    if st.st_uid != os.getuid() or stat.S_IMODE(st.st_mode) != 0o600:
        raise Refusal(f"Generated file owner or mode differs: {path}")


def _add_source(
    sources: dict[str, dict[str, Any]],
    path: Path,
    expected: str | None,
    role: str,
    *,
    allow_root: bool = False,
) -> dict[str, Any]:
    entry = _source_entry(path, expected, role, allow_root=allow_root)
    sources[str(Path(entry["path"]))] = entry
    return entry


def _load_verified_sources() -> dict[str, Any]:
    sources: dict[str, dict[str, Any]] = {}
    _add_source(sources, PLAN, PLAN_SHA, "plan")
    _add_source(sources, ADDENDUM, ADDENDUM_SHA, "addendum")
    _add_source(sources, AUDIT_SUMMARY, AUDIT_SUMMARY_SHA, "r83_audit_summary")
    _add_source(sources, AUDIT_TSV, AUDIT_TSV_SHA, "r83_audit_table")
    _add_source(sources, TRAINING_MANIFEST, si.TRAINING_EXPORT_SHA256, "training_manifest")
    _add_source(sources, FREEZE, FREEZE_SHA, "training_freeze")
    _add_source(sources, MAP_PLAN, MAP_PLAN_SHA, "map_plan")
    for chrom, path in MAPS.items():
        _add_source(sources, path, MAP_SHA[chrom], f"source_map_{chrom}")
    _add_source(sources, CP_BIN, FS_SHA, "cp_binary")
    _add_source(sources, TIME_BIN, TIME_SHA, "time_wrapper", allow_root=True)
    for chrom, path in TRAIN_SUMMARIES.items():
        _add_source(sources, path, TRAIN_SUMMARY_SHA[chrom], f"training_summary_{chrom}")
    _add_source(sources, STABILITY_IMPL, STABILITY_IMPL_SHA, "r83_input_implementation")
    _add_source(sources, OFFICIAL_IMPL, OFFICIAL_IMPL_SHA, "official_cp_contract")
    _add_source(sources, MULTICHROM_IMPL, MULTICHROM_IMPL_SHA, "rec_convention")
    for _name, info in official._dependency_hashes().items():
        path = Path(info["path"])
        _add_source(sources, path, info["sha256"], "official_dependency")
    _add_source(sources, Path(__file__), None, "r84_pilot_implementation")

    audit = json.loads(AUDIT_SUMMARY.read_text())
    if audit.get("status") != "PREFLIGHT_COMPLETE; no ChromoPainter calls":
        raise Refusal("R83 audit status differs")
    if audit.get("no_cp_invoked") is not True or audit.get("failures") != []:
        raise Refusal("R83 audit is not a no-CP clean preflight")
    if audit.get("window_count") != 15 or audit.get("common_marker_total") != 137_909:
        raise Refusal("R83 audit totals differ")
    if audit.get("script_sha256") != STABILITY_IMPL_SHA:
        raise Refusal("R83 audit implementation SHA-256 differs")
    if audit.get("manifest_sha256") != si.TRAINING_EXPORT_SHA256:
        raise Refusal("R83 audit training manifest SHA-256 differs")
    if len(audit.get("input_sha256", {})) != 151:
        raise Refusal("R83 audit source-hash map differs")

    training = json.loads(TRAINING_MANIFEST.read_text())
    roles = training.get("training_roles", {})
    if (
        roles.get("lr24_donor") != EXPECTED_LR24_DONORS
        or roles.get("lr_tune") != EXPECTED_RECIPIENTS
        or len(training.get("training_ids_ordered", [])) != 45
    ):
        raise Refusal("Training manifest roles or order differ from the frozen lists")
    if training.get("freeze_sha256") != FREEZE_SHA:
        raise Refusal("Training manifest freeze SHA-256 differs")
    if training.get("map_plan_sha256") != MAP_PLAN_SHA:
        raise Refusal("Training manifest map-plan SHA-256 differs")

    freeze = json.loads(FREEZE.read_text())
    if freeze.get("seed") != official.SEED:
        raise Refusal("Training freeze seed differs")
    if freeze.get("ordering") != "sha256(20261219:IID), byte lexical":
        raise Refusal("Training freeze ordering differs")

    audit_rows = []
    with AUDIT_TSV.open(newline="") as handle:
        audit_rows = list(csv.DictReader(handle, delimiter="\t"))
    if len(audit_rows) != 45:
        raise Refusal("R83 audit table row count differs")
    for chrom, spec in WINDOW_SPECS.items():
        info = next((w for w in audit["windows"] if w.get("window") == chrom), None)
        if info is None:
            raise Refusal(f"R83 audit lacks {chrom}")
        if (
            info.get("common_markers") != spec["shared_markers"]["full"]
            or info.get("common_markers_full") != spec["shared_markers"]["full"]
            or info.get("common_markers_odd") != spec["shared_markers"]["odd"]
            or info.get("common_markers_even") != spec["shared_markers"]["even"]
            or info.get("lr24_markers") != spec["source_markers"]["lr24"]
            or info.get("lr23_transfer_markers") != spec["source_markers"]["lr23_transfer"]
            or info.get("window_start_bp") != spec["start_bp"]
            or info.get("window_end_bp") != spec["end_bp"]
            or not all(info.get("strict_validation", {}).values())
        ):
            raise Refusal(f"R83 audit window facts differ for {chrom}")
        for row in [r for r in audit_rows if r.get("window") == chrom]:
            if (
                int(row["common_markers"]) != spec["shared_markers"]["full"]
                or int(row["subset_markers"]) != spec["shared_markers"][row["density"]]
                or row["lr24_gate"] != "True"
                or row["lr23_gate"] != "True"
                or row["phase_mismatches"] != "0"
            ):
                raise Refusal(f"R83 audit table row differs for {chrom}/{row['density']}")

    map_plan = json.loads(MAP_PLAN.read_text())
    for chrom, spec in WINDOW_SPECS.items():
        selected = [
            w for w in map_plan.get("windows", [])
            if w.get("chromosome") == chrom
        ]
        if len(selected) != 1 or selected[0].get("status") != "selected":
            raise Refusal(f"Map plan has no unique selected window for {chrom}")
        window = selected[0].get("window", {})
        if (
            window.get("start_bp") != spec["start_bp"]
            or window.get("end_bp") != spec["end_bp"]
            or window.get("anchors") != spec["map_anchors"]
        ):
            raise Refusal(f"Map plan window differs for {chrom}")

    for chrom in WINDOW_SPECS:
        summary = json.loads(TRAIN_SUMMARIES[chrom].read_text())
        if summary.get("export_sha256") != si.TRAINING_EXPORT_SHA256:
            raise Refusal(f"Training summary export SHA-256 differs for {chrom}")
        if summary.get("freeze_sha256") != FREEZE_SHA:
            raise Refusal(f"Training summary freeze SHA-256 differs for {chrom}")
        hashes = summary.get("input_sha256", {})
        if hashes.get(str(MAPS[chrom])) != MAP_SHA[chrom]:
            raise Refusal(f"Training summary source-map SHA-256 differs for {chrom}")
        if hashes.get(str(MAP_PLAN)) != MAP_PLAN_SHA:
            raise Refusal(f"Training summary map-plan SHA-256 differs for {chrom}")

    return {
        "sources": sources,
        "audit": audit,
        "training": training,
        "freeze": freeze,
        "audit_rows": audit_rows,
    }


def _read_map(chrom: str, spec: Mapping[str, Any]) -> tuple[tuple[int, ...], tuple[float, ...]]:
    rows = [
        line.split()
        for line in MAPS[chrom].read_text().splitlines()
        if line.strip()
    ]
    if len(rows) != spec["map_anchors"]:
        raise Refusal(f"{chrom} map anchor count differs")
    positions = []
    cms = []
    for row in rows:
        if len(row) != 4 or row[0] != chrom or not row[1] or not row[3].isdigit():
            raise Refusal(f"{chrom} map row is malformed")
        cm = float(row[2])
        if not math.isfinite(cm):
            raise Refusal(f"{chrom} map cM is nonfinite")
        positions.append(int(row[3]))
        cms.append(cm)
    positions = tuple(positions)
    cms = tuple(cms)
    if positions[-1] != spec["end_bp"] or positions[0] != spec["start_bp"]:
        raise Refusal(f"{chrom} map endpoints differ from the frozen window")
    if any(b <= a for a, b in zip(positions, positions[1:])):
        raise Refusal(f"{chrom} map positions are not strictly increasing")
    if any(b < a for a, b in zip(cms, cms[1:])):
        raise Refusal(f"{chrom} map cM decreases")
    if cms[-1] - cms[0] <= 0:
        raise Refusal(f"{chrom} map has no positive span")
    return positions, cms


def _interpolate_cm(
    map_positions: Sequence[int],
    map_cms: Sequence[float],
    position: int,
) -> float:
    if not map_positions or position < map_positions[0] or position > map_positions[-1]:
        raise Refusal(f"Marker outside source map: {position}")
    index = min(
        bisect.bisect_right(map_positions, position) - 1,
        len(map_positions) - 2,
    )
    start, end = map_positions[index], map_positions[index + 1]
    return map_cms[index] + (map_cms[index + 1] - map_cms[index]) * (
        position - start
    ) / (end - start)


def _build_rec(
    markers: Sequence[si.Marker],
    map_positions: Sequence[int],
    map_cms: Sequence[float],
) -> tuple[str, si.RecMap, si.GateResult, dict[str, Any]]:
    positions = tuple(m.pos for m in markers)
    if not markers or any(b <= a for a, b in zip(positions, positions[1:])):
        raise Refusal("Shared markers are empty or not strictly increasing")
    if len({m.chrom for m in markers}) != 1:
        raise Refusal("Shared markers mix chromosomes")
    interp = [_interpolate_cm(map_positions, map_cms, p) for p in positions]
    rates = [
        (interp[i + 1] - interp[i]) / (100.0 * (positions[i + 1] - positions[i]))
        for i in range(len(positions) - 1)
    ] + [0.0]
    rate_text = [format(rate, ".17g") for rate in rates]
    text = "start.pos\trecom.rate.perbp\n" + "".join(
        f"{pos}\t{value}\n" for pos, value in zip(positions, rate_text)
    )
    formatted = tuple(float(value) for value in rate_text)
    if formatted[-1] != 0.0:
        raise Refusal("Final shared rec rate is not zero")
    cm_by_position: dict[int, float] = {}
    cumulative = 0.0
    for i, pos in enumerate(positions):
        cm_by_position[pos] = cumulative
        if i + 1 < len(positions):
            cumulative += formatted[i] * (positions[i + 1] - pos) * 100.0
    rec = si.RecMap(positions=positions, rates=formatted, cm_by_position=cm_by_position)
    gate = si.gate_metrics(markers, rec)
    usable = formatted[:-1]
    floor_intervals = sum(rate <= 1e-15 for rate in usable)
    floor_added_cm = sum(
        max(0.0, 1e-15 - rate) * (positions[i + 1] - positions[i]) * 100.0
        for i, rate in enumerate(usable)
    )
    if not gate.gate:
        raise Refusal(f"Shared rec gate failed for {positions[0]}-{positions[-1]}")
    if floor_intervals != 0 or floor_added_cm != 0.0:
        raise Refusal("Shared rec contains a CP-floored interval")
    metrics = {
        "min_usable_rate_text": format(min(usable), ".17g"),
        "cp_floor_intervals": floor_intervals,
        "cp_floor_added_cm": floor_added_cm,
        "final_rate": 0.0,
        "gate": asdict(gate),
    }
    return text, rec, gate, metrics


def _subset_phase(
    source_phase: si.Phase,
    source_ids: Sequence[str],
    selected_positions: Sequence[int],
    desired_ids: Sequence[str],
) -> si.Phase:
    if len(set(source_ids)) != len(source_ids) or len(set(desired_ids)) != len(desired_ids):
        raise Refusal("Duplicate source or desired IDs")
    source_index = {iid: i for i, iid in enumerate(source_ids)}
    position_index = {pos: i for i, pos in enumerate(source_phase.positions)}
    missing_ids = [iid for iid in desired_ids if iid not in source_index]
    missing_positions = [pos for pos in selected_positions if pos not in position_index]
    if missing_ids or missing_positions:
        raise Refusal("Source phase lacks desired IDs or positions")
    indices = tuple(position_index[pos] for pos in selected_positions)
    rows = []
    for iid in desired_ids:
        row = source_phase.haplotypes[source_index[iid]]
        rows.append("".join(row[i] for i in indices))
    return si.Phase(n_ind=len(desired_ids), positions=tuple(selected_positions), haplotypes=tuple(rows))


def _phase_text(phase: si.Phase) -> str:
    return (
        f"{phase.n_ind}\n{len(phase.positions)}\nP "
        + " ".join(str(pos) for pos in phase.positions)
        + "\n"
        + "\n".join(phase.haplotypes)
        + "\n"
    )


def _ids_text(ids: Sequence[str]) -> str:
    return "".join(f"{iid}\t{iid}\t1\n" for iid in ids)


def _donors_text(ids: Sequence[str], donors: Sequence[str]) -> str:
    donor_set = set(donors)
    if len(donor_set) != len(donors):
        raise Refusal("Duplicate donor IDs")
    return "".join(
        f"{iid}\t{'D' if iid in donor_set else 'R'}\n" for iid in ids
    )


def _callability_text(
    phase: si.Phase,
    ids: Sequence[str],
    markers: Sequence[si.Marker],
    recipients: Sequence[str],
    expected: Sequence[int],
    *,
    label: str,
) -> tuple[str, dict[str, int]]:
    index = {iid: i for i, iid in enumerate(ids)}
    total = len(markers)
    observations: dict[str, int] = {}
    lines = ["sample\tobserved\ttotal\teligible"]
    for iid, wanted in zip(recipients, expected):
        if iid not in index:
            raise Refusal(f"{label}: recipient absent")
        hap = phase.haplotypes[index[iid]]
        observed = sum(ch in "01" for ch in hap)
        if observed != wanted:
            raise Refusal(f"{label}: callability count differs for {iid}")
        eligible = observed * 2 >= total
        if not eligible:
            raise Refusal(f"{label}: target callability below 50 percent for {iid}")
        observations[iid] = observed
        lines.append(f"{iid}\t{observed}\t{total}\t{'true' if eligible else 'false'}")
    if len(observations) != len(recipients):
        raise Refusal(f"{label}: recipient count differs")
    return "\n".join(lines) + "\n", observations


def _add_file(
    files: dict[str, dict[str, Any]],
    contents: dict[str, str],
    relative: str,
    text: str,
) -> dict[str, Any]:
    if relative in files:
        raise Refusal(f"Duplicate generated file: {relative}")
    data = text.encode()
    entry = {
        "path": relative,
        "sha256": hashlib.sha256(data).hexdigest(),
        "bytes": len(data),
        "mode": "0600",
        "uid": os.getuid(),
    }
    files[relative] = entry
    contents[relative] = text
    return entry


def _command_record(
    *,
    index: int,
    chrom: str,
    panel: str,
    density: str,
    ne: float,
    mu: float,
    pilot_root: Path,
    donors: Sequence[str],
    recipients: Sequence[str],
    config_sha256: str,
    phase_sha256: str,
    ids_sha256: str,
    rec_sha256: str,
) -> dict[str, Any]:
    ne_text = official._param_text(ne)
    mu_text = official._param_text(mu)
    combination_id = f"{chrom}:{panel}:{density}:{ne_text}:{mu_text}"
    probe_dir = pilot_root / "probes" / f"{chrom}_{panel}_{density}_{ne_text}_{mu_text}"
    prefix = probe_dir / "run"
    input_root = pilot_root / "inputs" / chrom / density
    argv = official._official_argv(
        cp_path=CP_BIN,
        config_path=input_root / f"{panel}.donors",
        ne=ne,
        mu=mu,
        phase_path=input_root / f"{panel}.phase",
        ids_path=input_root / f"{panel}.ids",
        rec_path=input_root / "shared.rec",
        prefix=prefix,
    )
    official._validate_argv_contract(argv)
    if argv[1:3] != ["cp", "-j"] or "-a" in argv:
        raise Refusal("Official command contains forbidden mode")
    if argv[0] != str(CP_BIN) or argv[4] != str(input_root / f"{panel}.donors"):
        raise Refusal("Official command CP/config path differs")
    if argv[18] != str(input_root / f"{panel}.phase") or argv[20] != str(input_root / f"{panel}.ids"):
        raise Refusal("Official command phase/ID path differs")
    if argv[22] != str(input_root / "shared.rec") or argv[24] != str(prefix):
        raise Refusal("Official command rec/prefix path differs")
    time_argv = [str(TIME_BIN), "-v", *argv]
    argv_hash = hashlib.sha256(
        json.dumps(argv, separators=(",", ":"), ensure_ascii=True).encode()
    ).hexdigest()
    time_hash = hashlib.sha256(
        json.dumps(time_argv, separators=(",", ":"), ensure_ascii=True).encode()
    ).hexdigest()
    return {
        "index": index,
        "combination_id": combination_id,
        "window": chrom,
        "panel": panel,
        "density": density,
        "ne": ne,
        "mu": mu,
        "ne_text": ne_text,
        "mu_text": mu_text,
        "donor_count": len(donors),
        "recipient_count": len(recipients),
        "donors": list(donors),
        "recipients": list(recipients),
        "config_path": str(input_root / f"{panel}.donors"),
        "config_sha256": config_sha256,
        "phase_path": str(input_root / f"{panel}.phase"),
        "phase_sha256": phase_sha256,
        "ids_path": str(input_root / f"{panel}.ids"),
        "ids_sha256": ids_sha256,
        "rec_path": str(input_root / "shared.rec"),
        "rec_sha256": rec_sha256,
        "argv": argv,
        "argv_sha256": argv_hash,
        "time_argv": time_argv,
        "time_argv_sha256": time_hash,
        "command": shlex.join(time_argv),
        "prefix": str(prefix),
        "probe_dir": str(probe_dir),
        "stdout_path": str(probe_dir / "stdout.log"),
        "stderr_path": str(probe_dir / "stderr.log"),
        "status_path": str(probe_dir / "status.json"),
        "chunkcounts_path": str(Path(str(prefix) + ".chunkcounts.out")),
        "emprob_path": str(Path(str(prefix) + ".EMprobs.out")),
    }


def _condition_summary(callability: Mapping[tuple[str, str, str], bool]) -> dict[str, Any]:
    unique_keys = list(callability)
    unique_total = len(unique_keys)
    unique_pass = sum(callability[key] for key in unique_keys)
    panel_total = unique_total * 2
    panel_pass = unique_pass * 2
    donor_pairs = sum(
        callability[key]
        for key in unique_keys
    )
    density_pairs = 0
    density_pass = 0
    for chrom in WINDOW_SPECS:
        for recipient in EXPECTED_RECIPIENTS:
            for other in ("odd", "even"):
                density_pairs += 1
                density_pass += int(
                    callability[(chrom, "full", recipient)]
                    and callability[(chrom, other, recipient)]
                )
    return {
        "unique_target_condition_count": unique_total,
        "unique_target_condition_pass": unique_pass,
        "panel_condition_count": panel_total,
        "panel_condition_pass": panel_pass,
        "donor_panel_pair_count": unique_total,
        "donor_panel_pair_pass": donor_pairs,
        "density_pair_count": density_pairs,
        "density_pair_pass": density_pass,
        "fixed_parameter_pair_count": unique_total,
        "fixed_parameter_pair_pass": unique_pass,
        "all_target_conditions_pass": unique_pass == unique_total,
        "all_matched_pairs_pass": (
            donor_pairs == unique_total
            and density_pass == density_pairs
            and unique_pass == unique_total
        ),
    }


def prepare_payload(
    pilot_root: Path = PILOT_ROOT,
    run_root: Path = RUN_DIR,
) -> dict[str, Any]:
    pilot_root = Path(pilot_root)
    run_root_meta = _check_run_root(run_root)
    loaded = _load_verified_sources()
    sources = loaded["sources"]
    audit = loaded["audit"]
    training = loaded["training"]
    training_ids = list(training["training_ids_ordered"])
    lr24_donors = list(training["training_roles"]["lr24_donor"])
    recipients = list(training["training_roles"]["lr_tune"])
    lr23_donors = [iid for iid in lr24_donors if iid != si.EXPECTED_REMOVED_DONOR]
    if len(lr23_donors) != 23:
        raise Refusal("LR23_transfer donor list differs")
    panel_donors = {"lr24": lr24_donors, "lr23_transfer": lr23_donors}
    panel_orders = {
        panel: list(donors) + list(recipients)
        for panel, donors in panel_donors.items()
    }
    if (
        si.validate_removed_donor(
            {"D": lr24_donors, "R": recipients},
            {"D": lr23_donors, "R": recipients},
            label="panels",
        )
        != si.EXPECTED_REMOVED_DONOR
    ):
        raise Refusal("Removed donor differs")
    for panel, order in panel_orders.items():
        expected = si.expected_panel_id_order(
            training_ids, panel_donors[panel], recipients
        )
        if order != expected:
            raise Refusal(f"Panel order differs for {panel}")

    map_data = {
        chrom: _read_map(chrom, spec)
        for chrom, spec in WINDOW_SPECS.items()
    }
    files: dict[str, dict[str, Any]] = {}
    contents: dict[str, str] = {}
    window_density: dict[str, dict[str, Any]] = {}
    callability_by_key: dict[tuple[str, str, str], bool] = {}
    phase_identity_totals: dict[str, int] = {chrom: 0 for chrom in WINDOW_SPECS}
    source_window_counts: dict[str, dict[str, int]] = {}

    for chrom, spec in WINDOW_SPECS.items():
        map_positions, map_cms = map_data[chrom]
        source_markers: dict[str, list[si.Marker]] = {}
        source_phases: dict[str, si.Phase] = {}
        source_ids: dict[str, list[str]] = {}
        source_window_counts[chrom] = {}
        for panel in PANELS:
            base = TRAIN_V1 / f"training_{chrom}"
            source_paths = {
                "markers": base / f"{panel}.markers.tsv",
                "phase": base / f"{panel}.phase",
                "ids": base / f"{panel}.ids",
                "donors": base / f"{panel}.donors",
                "rec": base / f"{panel}.rec",
            }
            hashes = audit["input_sha256"]
            for kind, path in source_paths.items():
                expected = hashes.get(str(path))
                if expected is None:
                    raise Refusal(f"R83 audit lacks source hash for {path}")
                _add_source(sources, path, expected, f"training_{chrom}_{panel}_{kind}")
            markers = si.read_marker_tsv(source_paths["markers"])
            phase = si.read_phase(source_paths["phase"])
            ids = si.read_ids(source_paths["ids"])
            donor_rows = si.read_donor_rows(source_paths["donors"])
            source_rec = si.read_rec(source_paths["rec"])
            roles = si.validate_role_rows(ids, donor_rows, training_ids)
            if roles != {"D": panel_donors[panel], "R": recipients}:
                raise Refusal(f"Source panel roles differ for {chrom}/{panel}")
            if len(markers) != spec["source_markers"][panel]:
                raise Refusal(f"Source marker count differs for {chrom}/{panel}")
            si.validate_window_alignment(
                markers,
                phase,
                source_rec,
                ids,
                label=f"{chrom}/{panel}/source",
                chrom=chrom,
                start_bp=spec["start_bp"],
                end_bp=spec["end_bp"],
            )
            si.validate_phase_codes(
                phase,
                ids,
                panel_donors[panel],
                recipients,
                label=f"{chrom}/{panel}/source",
            )
            if len(source_rec.rates) != len(markers):
                raise Refusal(f"Source rec length differs for {chrom}/{panel}")
            source_markers[panel] = markers
            source_phases[panel] = phase
            source_ids[panel] = ids
            source_window_counts[chrom][panel] = len(markers)

        common, id_mismatches = si.marker_intersection(
            source_markers["lr24"], source_markers["lr23_transfer"]
        )
        if id_mismatches != 0:
            raise Refusal(f"Shared marker ID mismatch for {chrom}")
        if len(common) != spec["shared_markers"]["full"]:
            raise Refusal(f"Shared marker count differs for {chrom}")
        splits = si.split_one_based_odd_even(common)
        for density in DENSITIES:
            markers = splits[density]
            if len(markers) != spec["shared_markers"][density]:
                raise Refusal(f"Shared marker count differs for {chrom}/{density}")
            if any(m.chrom != chrom for m in markers):
                raise Refusal(f"Shared marker chromosome differs for {chrom}/{density}")
            rec_text, rec, gate, rec_metrics = _build_rec(
                markers, map_positions, map_cms
            )
            if rec_metrics["min_usable_rate_text"] != EXPECTED_MIN_RATE_TEXT[(chrom, density)]:
                raise Refusal(f"Minimum usable rate differs for {chrom}/{density}")
            if rec.positions != tuple(m.pos for m in markers):
                raise Refusal(f"Shared rec positions differ for {chrom}/{density}")
            rec_rel = f"inputs/{chrom}/{density}/shared.rec"
            rec_entry = _add_file(files, contents, rec_rel, rec_text)

            section: dict[str, Any] = {
                "shared_markers": len(markers),
                "rec_path": rec_rel,
                "rec_sha256": rec_entry["sha256"],
                "min_usable_rate_text": rec_metrics["min_usable_rate_text"],
                "cp_floor_intervals": rec_metrics["cp_floor_intervals"],
                "cp_floor_added_cm": rec_metrics["cp_floor_added_cm"],
                "final_rate": rec_metrics["final_rate"],
                "gates": rec_metrics["gate"],
                "panels": {},
            }
            phase_by_panel: dict[str, si.Phase] = {}
            ids_by_panel: dict[str, list[str]] = {}
            for panel in PANELS:
                order = panel_orders[panel]
                phase = _subset_phase(
                    source_phases[panel],
                    source_ids[panel],
                    tuple(m.pos for m in markers),
                    order,
                )
                if phase.positions != tuple(m.pos for m in markers):
                    raise Refusal(f"Subset phase positions differ for {chrom}/{density}/{panel}")
                si.validate_phase_codes(
                    phase,
                    order,
                    panel_donors[panel],
                    recipients,
                    label=f"{chrom}/{density}/{panel}",
                )
                si.validate_window_alignment(
                    markers,
                    phase,
                    rec,
                    order,
                    label=f"{chrom}/{density}/{panel}",
                    chrom=chrom,
                    start_bp=spec["start_bp"],
                    end_bp=spec["end_bp"],
                )
                donor_rows = [
                    (iid, "D" if iid in panel_donors[panel] else "R")
                    for iid in order
                ]
                if si.validate_role_rows(order, donor_rows, training_ids) != {
                    "D": panel_donors[panel],
                    "R": recipients,
                }:
                    raise Refusal(f"Generated roles differ for {chrom}/{density}/{panel}")
                phase_rel = f"inputs/{chrom}/{density}/{panel}.phase"
                ids_rel = f"inputs/{chrom}/{density}/{panel}.ids"
                donors_rel = f"inputs/{chrom}/{density}/{panel}.donors"
                call_rel = f"inputs/{chrom}/{density}/{panel}.callability.tsv"
                phase_entry = _add_file(files, contents, phase_rel, _phase_text(phase))
                ids_entry = _add_file(files, contents, ids_rel, _ids_text(order))
                donors_entry = _add_file(files, contents, donors_rel, _donors_text(order, panel_donors[panel]))
                call_text, observations = _callability_text(
                    phase,
                    order,
                    markers,
                    recipients,
                    EXPECTED_CALLABILITY[(chrom, density)],
                    label=f"{chrom}/{density}/{panel}",
                )
                call_entry = _add_file(files, contents, call_rel, call_text)
                for recipient, observed in observations.items():
                    callability_by_key[(chrom, density, recipient)] = observed * 2 >= len(markers)
                phase_by_panel[panel] = phase
                ids_by_panel[panel] = order
                section["panels"][panel] = {
                    "phase_path": phase_rel,
                    "phase_sha256": phase_entry["sha256"],
                    "ids_path": ids_rel,
                    "ids_sha256": ids_entry["sha256"],
                    "donors_path": donors_rel,
                    "donors_sha256": donors_entry["sha256"],
                    "callability_path": call_rel,
                    "callability_sha256": call_entry["sha256"],
                    "callability_denominator": len(markers),
                    "callability_pass": len(recipients),
                    "callability_total": len(recipients),
                    "callability_observations": observations,
                    "donor_count": len(panel_donors[panel]),
                    "recipient_count": len(recipients),
                }
            phase_identity = si.phase_consistency(
                phase_by_panel["lr24"],
                phase_by_panel["lr23_transfer"],
                ids_by_panel["lr24"],
                ids_by_panel["lr23_transfer"],
                markers,
            )
            if (
                len(phase_identity.compared_ids) != 34
                or phase_identity.compared_values != 34 * len(markers)
                or phase_identity.mismatches != 0
            ):
                raise Refusal(f"Shared phase identity differs for {chrom}/{density}")
            phase_identity_totals[chrom] += phase_identity.compared_values
            section["phase_identity"] = {
                "compared_ids": len(phase_identity.compared_ids),
                "compared_values": phase_identity.compared_values,
                "mismatches": phase_identity.mismatches,
            }
            window_density[f"{chrom}/{density}"] = section

    for chrom, spec in WINDOW_SPECS.items():
        if phase_identity_totals[chrom] != spec["phase_identity_values"]:
            raise Refusal(f"Phase identity total differs for {chrom}")
        if source_window_counts[chrom] != spec["source_markers"]:
            raise Refusal(f"Source marker counts differ for {chrom}")

    conditions = _condition_summary(callability_by_key)
    if (
        conditions["unique_target_condition_count"] != 66
        or conditions["unique_target_condition_pass"] != 66
        or conditions["panel_condition_count"] != 132
        or conditions["panel_condition_pass"] != 132
        or conditions["donor_panel_pair_count"] != 66
        or conditions["donor_panel_pair_pass"] != 66
        or conditions["density_pair_count"] != 44
        or conditions["density_pair_pass"] != 44
        or conditions["fixed_parameter_pair_count"] != 66
        or conditions["fixed_parameter_pair_pass"] != 66
    ):
        raise Refusal("Frozen condition counts differ")

    commands = []
    for chrom, spec in WINDOW_SPECS.items():
        for panel in PANELS:
            for density in DENSITIES:
                for ne, mu in PARAMS:
                    input_prefix = f"inputs/{chrom}/{density}"
                    rec_sha = files[f"{input_prefix}/shared.rec"]["sha256"]
                    commands.append(
                        _command_record(
                            index=len(commands) + 1,
                            chrom=chrom,
                            panel=panel,
                            density=density,
                            ne=ne,
                            mu=mu,
                            pilot_root=pilot_root,
                            donors=panel_donors[panel],
                            recipients=recipients,
                            config_sha256=files[f"{input_prefix}/{panel}.donors"]["sha256"],
                            phase_sha256=files[f"{input_prefix}/{panel}.phase"]["sha256"],
                            ids_sha256=files[f"{input_prefix}/{panel}.ids"]["sha256"],
                            rec_sha256=rec_sha,
                        )
                    )
    if len(commands) != 24 or commands[0]["combination_id"] != FIRST_COMBINATION_ID:
        raise Refusal("Frozen 24-command order differs")
    if not all(command["donor_count"] in (23, 24) for command in commands):
        raise Refusal("Official command donor count differs")
    if not all(command["recipient_count"] == len(recipients) for command in commands):
        raise Refusal("Official command recipient count differs")
    if sum(command["combination_id"] == FIRST_COMBINATION_ID for command in commands) != 1:
        raise Refusal("First combination ID is not unique")

    commands_doc = {
        "format": "56run_wheat_cp_stability_pilot_v1_commands",
        "count": len(commands),
        "order": [command["combination_id"] for command in commands],
        "authorized_combination_ids": [FIRST_COMBINATION_ID],
        "auto_expansion": False,
        "official_i": official.OFFICIAL_I,
        "seed": official.SEED,
        "time_wrapper": str(TIME_BIN),
        "cp_argv_length": 25,
        "no_adaptive_flag": True,
        "commands": commands,
    }
    commands_text = _json_text(commands_doc)
    commands_entry = _add_file(files, contents, "commands.json", commands_text)
    first = commands[0]
    if (
        Path(first["argv"][4]) != pilot_root / "inputs/chr1A/full/lr24.donors"
        or Path(first["argv"][18]) != pilot_root / "inputs/chr1A/full/lr24.phase"
        or Path(first["argv"][20]) != pilot_root / "inputs/chr1A/full/lr24.ids"
        or Path(first["argv"][22]) != pilot_root / "inputs/chr1A/full/shared.rec"
        or Path(first["argv"][24]) != pilot_root / "probes/chr1A_lr24_full_100_0.01/run"
    ):
        raise Refusal("First-probe complete command differs")

    manifest = {
        "format": "56run_wheat_cp_stability_pilot_v1",
        "stage": "R84 input construction and validation",
        "status": "INPUTS_READY; no ChromoPainter calls",
        "no_cp_invoked": True,
        "formal_selection": False,
        "run_root": run_root_meta,
        "plan": {"path": str(PLAN), "sha256": PLAN_SHA},
        "addendum": {"path": str(ADDENDUM), "sha256": ADDENDUM_SHA},
        "audit_v3": {
            "summary_path": str(AUDIT_SUMMARY),
            "summary_sha256": AUDIT_SUMMARY_SHA,
            "table_path": str(AUDIT_TSV),
            "table_sha256": AUDIT_TSV_SHA,
        },
        "sources": [sources[key] for key in sorted(sources)],
        "files": [files[key] for key in sorted(files)],
        "window_specs": {
            chrom: {
                **spec,
                "map_path": str(MAPS[chrom]),
                "map_sha256": MAP_SHA[chrom],
                "map_anchors": spec["map_anchors"],
                "source_marker_counts": source_window_counts[chrom],
            }
            for chrom, spec in WINDOW_SPECS.items()
        },
        "window_density": window_density,
        "conditions": conditions,
        "phase_identity_total_values": sum(phase_identity_totals.values()),
        "commands": {
            "file": "commands.json",
            "sha256": commands_entry["sha256"],
            "count": len(commands),
            "first_combination_id": FIRST_COMBINATION_ID,
            "authorized_combination_ids": [FIRST_COMBINATION_ID],
            "auto_expansion": False,
            "no_adaptive_flag": True,
            "cp_argv_length": 25,
            "time_wrapper": str(TIME_BIN),
            "order": [command["combination_id"] for command in commands],
        },
        "first_probe": {
            "executed": False,
            "authorized": True,
            "index": first["index"],
            "combination_id": first["combination_id"],
            "argv": first["argv"],
            "argv_sha256": first["argv_sha256"],
            "time_argv": first["time_argv"],
            "time_argv_sha256": first["time_argv_sha256"],
            "command": first["command"],
            "prefix": first["prefix"],
            "probe_dir": first["probe_dir"],
            "stdout_path": first["stdout_path"],
            "stderr_path": first["stderr_path"],
            "status_path": first["status_path"],
            "chunkcounts_path": first["chunkcounts_path"],
            "expected_chunkcounts_shape": [first["recipient_count"], first["donor_count"]],
            "input_hashes": {
                "config": first["config_sha256"],
                "phase": first["phase_sha256"],
                "ids": first["ids_sha256"],
                "rec": first["rec_sha256"],
            },
        },
        "execution_interface": {
            "preflight": (
                "python scripts/wheat_panel/stability_pilot.py run-first "
                f"--combination {FIRST_COMBINATION_ID}"
            ),
            "execute": (
                "python scripts/wheat_panel/stability_pilot.py run-first "
                f"--combination {FIRST_COMBINATION_ID} --execute"
            ),
            "auto_expansion": False,
            "remaining_combinations_not_authorized": 23,
        },
    }
    manifest_text = _json_text(manifest)
    return {
        "pilot_root": str(pilot_root),
        "run_root": str(run_root),
        "sources": sources,
        "files": files,
        "contents": contents,
        "commands": commands,
        "commands_doc": commands_doc,
        "manifest": manifest,
        "manifest_text": manifest_text,
        "manifest_sha256": _sha_text(manifest_text),
        "first_command": first,
        "counts": conditions,
        "phase_identity_total_values": sum(phase_identity_totals.values()),
        "audit": audit,
    }


def _summary(payload: Mapping[str, Any], mode: str) -> dict[str, Any]:
    manifest = payload["manifest"]
    return {
        "mode": mode,
        "status": manifest["status"],
        "pilot_root": payload["pilot_root"],
        "manifest_sha256": payload["manifest_sha256"],
        "file_count": len(payload["files"]),
        "command_count": manifest["commands"]["count"],
        "first_combination_id": manifest["commands"]["first_combination_id"],
        "authorized_combination_ids": manifest["commands"]["authorized_combination_ids"],
        "auto_expansion": manifest["commands"]["auto_expansion"],
        "no_cp_invoked": manifest["no_cp_invoked"],
        "conditions": manifest["conditions"],
        "phase_identity_total_values": payload["phase_identity_total_values"],
        "first_probe": manifest["first_probe"],
    }


def build_pilot(pilot_root: Path = PILOT_ROOT, run_root: Path = RUN_DIR) -> dict[str, Any]:
    pilot_root = _validate_fresh_pilot_root(pilot_root, run_root)
    if shutil.disk_usage(pilot_root.parent).free < 512 * 1024**2:
        raise OSError("Insufficient free space: need at least 512 MiB")
    payload = prepare_payload(pilot_root, run_root)
    _make_dir(pilot_root)
    for relative in sorted(payload["contents"]):
        path = pilot_root / relative
        _make_dir(path.parent)
        _write_exclusive(path, payload["contents"][relative])
    _write_exclusive(pilot_root / "manifest.json", payload["manifest_text"])
    check_pilot(pilot_root, run_root)
    return payload


def _check_expected_tree(payload: Mapping[str, Any], pilot_root: Path) -> None:
    expected_files = set(payload["files"]) | {"manifest.json"}
    actual_files: set[str] = set()
    for path in pilot_root.rglob("*"):
        relative = path.relative_to(pilot_root)
        if relative.parts and relative.parts[0] == "probes":
            continue
        if path.is_symlink():
            raise Refusal(f"Generated tree contains a symlink: {path}")
        if path.is_dir():
            st = path.lstat()
            if st.st_uid != os.getuid() or stat.S_IMODE(st.st_mode) != 0o700:
                raise Refusal(f"Generated directory owner or mode differs: {path}")
        elif path.is_file():
            actual_files.add(str(relative))
    if actual_files != expected_files:
        extra = sorted(actual_files - expected_files)
        missing = sorted(expected_files - actual_files)
        raise Refusal(f"Generated tree file set differs: extra={extra[:5]} missing={missing[:5]}")
    for relative in sorted(expected_files):
        _check_output_file(pilot_root / relative)
    _ensure_dir(pilot_root)


def check_pilot(pilot_root: Path = PILOT_ROOT, run_root: Path = RUN_DIR) -> dict[str, Any]:
    pilot_root = _validate_existing_pilot_root(pilot_root, run_root)
    payload = prepare_payload(pilot_root, run_root)
    _check_expected_tree(payload, pilot_root)
    for relative, entry in payload["files"].items():
        path = pilot_root / relative
        _check_output_file(path)
        if path.read_text() != payload["contents"][relative]:
            raise Refusal(f"Generated file differs from reconstructed input: {relative}")
        if si.sha256_file(path) != entry["sha256"]:
            raise Refusal(f"Generated file SHA-256 differs: {relative}")
    manifest_path = pilot_root / "manifest.json"
    _check_output_file(manifest_path)
    if manifest_path.read_text() != payload["manifest_text"]:
        raise Refusal("Generated manifest differs from reconstructed manifest")
    if si.sha256_file(manifest_path) != payload["manifest_sha256"]:
        raise Refusal("Manifest self-check SHA-256 differs")
    return payload


def _parse_resources(text: str) -> dict[str, Any]:
    def match(pattern: str) -> re.Match[str]:
        found = re.search(pattern, text, re.M)
        if not found:
            raise Refusal("GNU time resource line is missing")
        return found

    user = float(match(r"^\s*User time \(seconds\): ([0-9.]+)\s*$").group(1))
    system = float(match(r"^\s*System time \(seconds\): ([0-9.]+)\s*$").group(1))
    elapsed_text = match(
        r"^\s*Elapsed \(wall clock\) time \(h:mm:ss or m:ss\): "
        r"(?:(?:(\d+):)?(\d+):(\d+(?:\.\d+)?))\s*$"
    )
    hours_text, minutes_text, seconds_text = elapsed_text.groups()
    elapsed = (
        int(hours_text or 0) * 3600.0
        + int(minutes_text) * 60.0
        + float(seconds_text)
    )
    percent = int(match(r"^\s*Percent of CPU this job got: (\d+)%\s*$").group(1))
    rss = int(match(r"^\s*Maximum resident set size \(kbytes\): (\d+)\s*$").group(1))
    exit_status = int(match(r"^\s*Exit status: (\d+)\s*$").group(1))
    return {
        "user_seconds": user,
        "system_seconds": system,
        "cpu_seconds": user + system,
        "elapsed_text": elapsed_text.group(0),
        "elapsed_seconds": elapsed,
        "percent_cpu": percent,
        "max_rss_kbytes": rss,
        "exit_status": exit_status,
    }


def _strict_chunkcounts(
    text: str,
    donors: Sequence[str],
    recipients: Sequence[str],
) -> dict[str, Any]:
    header = official._parse_chunkcounts(text, donors, recipients)
    if header[1:] != list(donors):
        raise Refusal("Official chunkcounts donor order differs")
    lines = text.splitlines()
    rows = [line.split() for line in lines[1:]]
    if [row[0] for row in rows] != list(recipients):
        raise Refusal("Official chunkcounts recipient order differs")
    row_sums = []
    for row in rows:
        values = [float(value) for value in row[1:]]
        row_sum = sum(values)
        if not math.isfinite(row_sum) or row_sum <= 0.0:
            raise Refusal("Official chunkcounts row sum is not finite and positive")
        row_sums.append(row_sum)
    return {
        "header": header,
        "shape": [len(rows), len(header) - 1],
        "row_sums": row_sums,
        "max_row_sum": max(row_sums),
    }


def _single_core_limit() -> None:
    official.limit()
    cpus = sorted(os.sched_getaffinity(0))
    if not cpus:
        raise OSError("No CPU is available for the single-core probe")
    os.sched_setaffinity(0, {cpus[0]})


def _select_first_command(payload: Mapping[str, Any], combination: str) -> dict[str, Any]:
    if combination != FIRST_COMBINATION_ID:
        raise Refusal("Only the explicitly selected first combination is authorized")
    commands = payload["commands"]
    if len(commands) != 24 or commands[0]["combination_id"] != combination:
        raise Refusal("Command table does not start with the selected first combination")
    return commands[0]


def _assert_fresh_probe(command: Mapping[str, Any], pilot_root: Path) -> Path:
    probe_dir = Path(command["probe_dir"])
    expected = pilot_root / "probes" / (
        f"{command['window']}_{command['panel']}_{command['density']}_"
        f"{command['ne_text']}_{command['mu_text']}"
    )
    if probe_dir != expected:
        raise Refusal("First-probe output directory differs")
    if probe_dir.is_symlink() or probe_dir.exists():
        raise FileExistsError(probe_dir)
    probes = pilot_root / "probes"
    if probes.exists() or probes.is_symlink():
        _ensure_dir(probes)
    return probe_dir


def _write_status(status: Mapping[str, Any], path: Path) -> None:
    _write_exclusive(path, _json_text(status))


def _execute_first(payload: Mapping[str, Any], command: Mapping[str, Any]) -> dict[str, Any]:
    pilot_root = _validate_existing_pilot_root(
        Path(payload["pilot_root"]), Path(payload["run_root"])
    )
    probe_dir = _assert_fresh_probe(command, pilot_root)
    _source_entry(CP_BIN, FS_SHA, "cp_binary")
    _source_entry(TIME_BIN, TIME_SHA, "time_wrapper", allow_root=True)
    if command["donor_count"] != 24 or command["recipient_count"] != 11:
        raise Refusal("First-probe donor/recipient counts differ from 11x24")
    available = sorted(os.sched_getaffinity(0))
    if not available:
        raise OSError("No CPU is available for the single-core probe")
    selected_cpu = available[0]
    timeout = float(official.JOB_TIMEOUT_SECONDS)
    env = os.environ.copy()
    env.update(official.THREAD_ENV)
    _make_dir(probe_dir.parent)
    _make_dir(probe_dir)
    stdout_path = Path(command["stdout_path"])
    stderr_path = Path(command["stderr_path"])
    status_path = Path(command["status_path"])
    if any(path.exists() or path.is_symlink() for path in (stdout_path, stderr_path, status_path)):
        raise FileExistsError("Fresh probe log paths required")
    status: dict[str, Any] = {
        "format": "56run_wheat_cp_stability_pilot_v1_probe",
        "status": "FAILED",
        "combination_id": command["combination_id"],
        "command": command["command"],
        "argv": command["argv"],
        "argv_sha256": command["argv_sha256"],
        "time_argv": command["time_argv"],
        "time_argv_sha256": command["time_argv_sha256"],
        "cp_binary": str(CP_BIN),
        "cp_binary_sha256": FS_SHA,
        "single_core": True,
        "selected_cpu": selected_cpu,
        "thread_env": dict(official.THREAD_ENV),
        "timeout_seconds": timeout,
        "cp_invoked": False,
        "executed_combinations": [command["combination_id"]],
        "remaining_combinations_not_run": 23,
        "auto_expansion": False,
        "probe_dir": str(probe_dir),
        "stdout_path": str(stdout_path),
        "stderr_path": str(stderr_path),
        "chunkcounts_path": command["chunkcounts_path"],
        "started_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
    }
    proc = None
    stdout_fd = os.open(
        stdout_path,
        os.O_WRONLY | os.O_CREAT | os.O_EXCL | os.O_NOFOLLOW,
        0o600,
    )
    os.fchmod(stdout_fd, 0o600)
    try:
        stderr_fd = os.open(
            stderr_path,
            os.O_WRONLY | os.O_CREAT | os.O_EXCL | os.O_NOFOLLOW,
            0o600,
        )
    except BaseException:
        os.close(stdout_fd)
        raise
    os.fchmod(stderr_fd, 0o600)
    failure: BaseException | None = None
    try:
        start = time.monotonic()
        deadline = start + timeout
        timed_out = False
        stop_reason = None
        try:
            proc = subprocess.Popen(
                [str(TIME_BIN), "-v", *command["argv"]],
                stdout=stdout_fd,
                stderr=stderr_fd,
                cwd=str(probe_dir),
                env=env,
                preexec_fn=_single_core_limit,
                start_new_session=True,
            )
        except BaseException:
            if proc is not None:
                official._stop_process_group(proc)
            raise
        status["cp_invoked"] = True
        child_cwd = os.readlink(f"/proc/{proc.pid}/cwd")
        if child_cwd != str(probe_dir):
            official._stop_process_group(proc)
            raise Refusal("CP child cwd differs from the fresh probe directory")
        while True:
            try:
                proc.wait(timeout=0.5)
            except subprocess.TimeoutExpired:
                pass
            if proc.returncode is not None:
                break
            if time.monotonic() >= deadline:
                stop_reason = f"probe timeout after {timeout:g}s"
                timed_out = True
                official._stop_process_group(proc)
                break
        status.update(
            {
                "exit": proc.returncode,
                "timed_out": timed_out,
                "stop_reason": stop_reason,
                "elapsed_wall_seconds": time.monotonic() - start,
                "stdout_sha256": si.sha256_file(stdout_path),
                "stderr_sha256": si.sha256_file(stderr_path),
            }
        )
        stdout_text = stdout_path.read_text()
        stderr_text = stderr_path.read_text()
        try:
            resources = _parse_resources(stderr_text)
        except Exception as exc:
            status["resource_error"] = str(exc)
            resources = None
        if resources is not None:
            status["resources"] = resources
        combined = stdout_text + "\n" + stderr_text
        log = official._parse_stdout(
            combined,
            command["argv"],
            command["donor_count"],
            command["recipient_count"],
            command["ne"],
            command["mu"],
        )
        status["stdout_log"] = log
        chunkcounts_path = Path(command["chunkcounts_path"])
        _assert_real_file(chunkcounts_path, "official chunkcounts")
        chunkcounts_text = chunkcounts_path.read_text()
        chunkcounts = _strict_chunkcounts(
            chunkcounts_text,
            command["donors"],
            command["recipients"],
        )
        status["chunkcounts"] = chunkcounts
        status["chunkcounts_sha256"] = si.sha256_file(chunkcounts_path)
        if proc.returncode != 0 or timed_out or stop_reason:
            raise Refusal(stop_reason or f"CP exited with status {proc.returncode}")
        if resources is None or resources["exit_status"] != proc.returncode:
            raise Refusal("GNU time resource exit status differs from CP exit status")
        if status["chunkcounts"]["shape"] != [11, 24]:
            raise Refusal("First-probe chunkcounts shape differs from 11x24")
        status["status"] = "COMPLETE"
    except BaseException as exc:
        failure = exc
        if proc is not None and proc.poll() is None:
            official._stop_process_group(proc)
        status["error"] = str(exc)
        if proc is not None:
            status["exit"] = proc.returncode
    finally:
        os.close(stdout_fd)
        os.close(stderr_fd)

    files = []
    total_bytes = 0
    try:
        for path in sorted(probe_dir.iterdir()):
            if path.is_symlink():
                raise Refusal(f"Probe output contains a symlink: {path}")
            if path.is_file():
                size = path.stat().st_size
                total_bytes += size
                files.append({"name": path.name, "bytes": size})
    except Exception as exc:
        status["output_scan_error"] = str(exc)
        if failure is None:
            failure = exc
    status["output_files_before_status"] = files
    status["output_disk_bytes_before_status"] = total_bytes
    status["disk_free_bytes_after"] = shutil.disk_usage(probe_dir).free
    status["finished_utc"] = time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime())
    _write_status(status, status_path)
    if failure is not None:
        raise failure
    if status["status"] != "COMPLETE":
        raise Refusal("First probe did not complete")
    return status


def _parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(description=__doc__)
    sub = parser.add_subparsers(dest="mode", required=True)
    sub.add_parser("build", help="create the fresh pilot_v1 input tree and verify it")
    sub.add_parser("check", help="reconstruct and verify the existing pilot_v1 tree")
    run = sub.add_parser(
        "run-first",
        help="preflight or explicitly execute only the first resource probe",
    )
    run.add_argument("--combination", required=True)
    run.add_argument("--execute", action="store_true")
    return parser


def main(argv: Sequence[str] | None = None) -> int:
    args = _parser().parse_args(argv)
    try:
        if args.mode == "build":
            payload = build_pilot()
            print(json.dumps(_summary(payload, "build"), indent=2, sort_keys=True))
            return 0
        if args.mode == "check":
            payload = check_pilot()
            print(json.dumps(_summary(payload, "check"), indent=2, sort_keys=True))
            return 0
        if args.combination != FIRST_COMBINATION_ID:
            raise Refusal("Only the explicitly selected first combination is authorized")
        payload = check_pilot()
        combination = _select_first_command(payload, args.combination)
        _assert_fresh_probe(combination, Path(payload["pilot_root"]))
        if not args.execute:
            print(
                json.dumps(
                    {
                        "mode": "run-first-preflight",
                        "executed": False,
                        "cp_invoked": False,
                        "combination_id": combination["combination_id"],
                        "argv": combination["argv"],
                        "argv_sha256": combination["argv_sha256"],
                        "time_argv": combination["time_argv"],
                        "time_argv_sha256": combination["time_argv_sha256"],
                        "command": combination["command"],
                        "probe_dir": combination["probe_dir"],
                        "authorized_combination_ids": [FIRST_COMBINATION_ID],
                        "auto_expansion": False,
                        "remaining_combinations_not_run": 23,
                    },
                    indent=2,
                    sort_keys=True,
                )
            )
            return 0
        status = _execute_first(payload, combination)
        print(json.dumps(status, indent=2, sort_keys=True, allow_nan=False))
        return 0
    except (Refusal, ValueError, OSError, FileExistsError) as exc:
        print(f"refused: {exc}", file=sys.stderr)
        return 2


if __name__ == "__main__":
    raise SystemExit(main())
