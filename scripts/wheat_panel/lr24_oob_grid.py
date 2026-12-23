#!/usr/bin/env python3
"""R94 LR24-only OOB all-versus-all grid command harness.

This module freezes the 15-window x 20-cell LR24 all-versus-all OOB plan, checks
the R92 input closure and pinned helpers/Binaries, and prepares explicit pilot
and remaining execution stages.  In R94 it is exercised only through the
no-CP ``plan`` mode and tests; all CP execution paths require ``--execute``.

R94b adds a thin adapter to the sole authoritative ``lr24_oob_score.score_oob``
scorer and an explicit standalone score command.  It does not run FineStructure
non-CP operations, k/c searches, automatic fine-grid expansion, or c
calibration.  Every CP invocation is limited to one CPU, 4 GiB address space and
1800 seconds, and existing output roots are refused.
"""
from __future__ import annotations

import argparse
import csv
import hashlib
import json
import math
import os
import shlex
import shutil
import signal
import stat
import subprocess
import sys
import time
from pathlib import Path
from typing import Any, Callable, Mapping, Sequence

import lr24_oob_score as lrs
import predictive_grid_official as official
import predictive_oob_corners as legacy_corners
import stability_inputs as si
import stability_pilot as sp

Refusal = official.Refusal

ROOT = Path("/data/home/tusr1/01projects/vmap4/22popstruct.genome")
RUN_DIR = ROOT / "56run_wheat_cp_stability"
INPUT_ROOT = RUN_DIR / "oob_inputs_v1"
PILOT_ROOT = RUN_DIR / "oob_pilot_v1"
REMAINING_ROOT = RUN_DIR / "oob_remaining_v1"
OOB_PLAN = RUN_DIR / "OOB_PLAN.md"
SCRIPT = Path(__file__).resolve()
RUNNER_DIR = SCRIPT.parent
TEST_SCRIPT = RUNNER_DIR / "test_lr24_oob_grid.py"

FREEZE = Path(sp.FREEZE)
OLD_PLAN = Path(
    "/data/home/tusr1/01projects/vmap4/22popstruct.genome/"
    "53run_wheat_ibd_calibration/cp/predictive_v1/oob_corner_plan.json"
)
OLD_CORNER_ROOT = OLD_PLAN.parent / "oob_corners_v1"

INPUT_MANIFEST_SHA = "4cc364fb1d23cf68bd5711c292835721787393a23c7f394e9178988efafb22d5"
FREEZE_SHA = "974e9e8a1706fe5876d4721d2fdcb0a180121999048afe5d0fb7af8bf3ddf948"
OLD_PLAN_SHA = "10a24e82d1273b1edcba3be5ac30d6337b6ec4851676609dbab91a04bf235ace"
OLD_SUMMARY_SHA = "f0e1c9fe77d63998ec773fb82c819a1808c63ead68fa12936b1573f8cec92066"

CP_PATH = sp.CP_BIN
CP_SHA = sp.FS_SHA
TIME_PATH = sp.TIME_BIN
TIME_SHA = sp.TIME_SHA
LEGACY_FORWARD_SHA = (
    "69b4c7eee0066ce7ebdc70b432330c38ad91adb48957795301f0473b54910830"
)
SEED = official.SEED
PARAMETER_CONTRACT = (24, 24, 23)
STAGE_CP_LIMIT_SECONDS = official.JOB_TIMEOUT_SECONDS
STAGE_CP_ADDRESS_SPACE_BYTES = 4 * 1024**3
MAX_STAGE_BYTES = 2 * 1024**3
STAGE_RESERVE_BYTES = 256 * 1024**2
FREE_SPACE_FLOOR_BYTES = 1024**4
FORWARD_ABS_TOL = official.ABS_TOL
FORWARD_CALL_TOL = official.CALL_TOL
EVALUATION_FORMAT = "wheat_cp_lr24_oob_grid_v1_r94b_evaluation"
SCORE_FORMAT = "wheat_cp_lr24_oob_grid_v1_score"
SCORE_PLAN_FORMAT = "wheat_cp_lr24_oob_grid_v1_score_plan"
SCORE_ROOT = RUN_DIR / "oob_score_v1"
SCORE_SCRIPT = RUNNER_DIR / "lr24_oob_score.py"
SCORE_SHA = "4dbc7a095eeca2a816a997c18687dc42a3d50524d469c9760f027c2e58887dcf"
COMPONENT_LEDGER = (
    ROOT / "52run_finescale_ibd_multiregion/design_v2/usage_ledger.tsv"
)
COMPONENT_LEDGER_SHA = (
    "31afd52ada3fd3351af571e663a24af85f55c2f3979facbce33d55b51545d72f"
)
SG_NAMES = ("A", "B", "D")
STAGE_ORDER = ("pilot", "remaining")
STAGE_ROOT = {"pilot": PILOT_ROOT, "remaining": REMAINING_ROOT}
STAGE_COUNTS = {"pilot": 12, "remaining": 288}
STAGE_FORMAT = "wheat_cp_lr24_oob_grid_v1_stage"
CELL_FORMAT = "wheat_cp_lr24_oob_grid_v1_cell"
VERIFICATION_FORMAT = "wheat_cp_lr24_oob_grid_v1_pilot_verification"
DRY_RUN_FORMAT = "wheat_cp_lr24_oob_grid_v1_dry_run"

INPUT_FILE_NAMES = ("markers.tsv", "donors.phase", "donors.ids", "donors.rec")
CP_OUTPUT_SUFFIXES = (
    ".chunkcounts.out",
    ".chunklengths.out",
    ".EMprobs.out",
    ".mutationprobs.out",
    ".prop.out",
    ".regionchunkcounts.out",
    ".regionsquaredchunkcounts.out",
    ".samples.out.gz",
)

EXPECTED_WINDOWS = (
    "chr1A",
    "chr2A",
    "chr3A",
    "chr4A",
    "chr5A",
    "chr1B",
    "chr2B",
    "chr3B",
    "chr4B",
    "chr5B",
    "chr1D",
    "chr2D",
    "chr3D",
    "chr4D",
    "chr5D",
)
PILOT_WINDOWS = ("chr1A", "chr1B", "chr1D")
EXPECTED_NE = (10, 100, 1000, 10000, 100000)
EXPECTED_MU = (0.0001, 0.001, 0.01, 0.1)
CORNER_NE = (10, 100000)
CORNER_MU = (0.0001, 0.1)
EXPECTED_DONORS = (
    "ABD_0339",
    "ABD_0058",
    "ABD_0085_0219_P1845A",
    "JZ145",
    "ABD_1115",
    "JZ101",
    "ABD_0162",
    "ABD_0194",
    "ABD_0878",
    "SAMEA10943998",
    "SAMEA10944077",
    "JZ130",
    "SAMEA10944093",
    "ABD_0875",
    "SAMEA10944390",
    "ABD_0636_P1362A",
    "SAMEA10944075",
    "ABD_0241",
    "ABD_0624_P1507A",
    "ABD_0881",
    "SAMEA10943955",
    "ABD_0103_P1784A",
    "ABD_0110_P1833A",
    "ABD_0778",
)
OLD_RECIPIENT = "ABD_0339"
INPUT_SUMMARY_SHA = {
    "chr1A": "50c9748e36505ef2243b090131defc7eea93856493c5ab02507301f241c0ab81",
    "chr2A": "8a9495c7835d9e8edc1d83a4c7647f01428ea2e71f9b8b794ba31b8e6e9d5449",
    "chr3A": "95462ec005135020c5d66b57752f3b8aa90b544d01c46837ca2c70c8dcf20acf",
    "chr4A": "7f003393e465c4855768a0c9704fe977bce5cf7be0200b29e79335c70b1f6662",
    "chr5A": "0b2a0fec2cfcd9b902f429d5c9fba8beb7ca03316d45aca0a11c678e23b55c03",
    "chr1B": "7a1663b329d3e780d424d4ce46025d633f92cdc3f8eb81b4d1f074f90aaceb33",
    "chr2B": "14d21c0b48948dbdafc6a825374f4a173669f6cb09746a33675963d03b06ee32",
    "chr3B": "aa2be13b9639394969e669a49d4816d1c015264763b7be22f5ba18790b8c6cbc",
    "chr4B": "707f0d333a90261b42d0186edf5dec784568af6f1be2d4abd758b463f8034e86",
    "chr5B": "35836048326bcce0b23db7f646163c9e987d7682f8cb834439f136082e64d71b",
    "chr1D": "d80aaf9f0090658cb5700f8ac50aceae12e255edce67903e5347bd1b1f56c3da",
    "chr2D": "548743a045e7ef6788470a6fad9319198c8d1e1db564fb8709a9502649caedd8",
    "chr3D": "22cbc434332e22e13b4a700826b1a575641fd60c9eb95ae2ef6c22c24ca04f09",
    "chr4D": "d7bad60e69e29703c4af22f8ae04cf6201aaa30ae23350f72371a0c479853ddf",
    "chr5D": "7868fe263d20f14ae10d7e5e6850bcb0c12097041dd0814c2deaa4b103c41790",
}
PINNED_MODULE_SPECS = (
    ("authoritative_oob_scoring", SCORE_SCRIPT, SCORE_SHA),
    ("r92_input_builder", RUNNER_DIR / "lr24_oob_inputs.py",
     "9f9559f0e00d45031dfba65173069425cff6527b4ea63a6d437b8b0c2cdf6c54"),
    ("legacy_oob_forward", RUNNER_DIR / "predictive_oob_corners.py",
     LEGACY_FORWARD_SHA),
    ("official_grid_parser", RUNNER_DIR / "predictive_grid_official.py",
     "90ce8b3a22cb89d8c5b1e81c5cf4d858aabdd842f5a69ee74a5ac5f30eeded7c"),
    ("stability_pilot", RUNNER_DIR / "stability_pilot.py",
     "b93cc5539ae39911d2606aae91937e565f51f052cfb9f3dc4bdfe2b2f6e80656"),
    ("stability_inputs", RUNNER_DIR / "stability_inputs.py",
     "9fffee24a49ee39ef6e554e6aec192db4175bd1f3813fc49c162aa5b41ecf5ad"),
    ("lr24_limit_helper", RUNNER_DIR / "multiregion_lr24_cp.py",
     "a2ca30bab9e68f60682afb44f4535bc3536453d555eee778568e4edef20cc10b"),
    ("legacy_forward_floor", RUNNER_DIR / "cp_likelihood_toy.py",
     "7cbbe9cebf25b77819ab330b4996d82146eb465835035fc5fc73c6a8d8bc0dbb"),
)


def _utc() -> str:
    return time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime())


def _abs(path: Path | str) -> Path:
    return Path(os.path.abspath(str(path)))


def _canonical_bytes(obj: Any) -> bytes:
    return json.dumps(
        obj, ensure_ascii=False, sort_keys=True, separators=(",", ":"),
        allow_nan=False,
    ).encode()


def _digest(obj: Any) -> str:
    return hashlib.sha256(_canonical_bytes(obj)).hexdigest()


def _argv_digest(argv: Sequence[str]) -> str:
    return hashlib.sha256(
        b"\0".join(item.encode() for item in argv)
    ).hexdigest()


def _read_json_file(path: Path, label: str) -> dict[str, Any]:
    path = _abs(path)
    sp._assert_real_file(path, label)
    try:
        obj = json.loads(path.read_text())
    except Exception as exc:
        raise Refusal(f"Invalid {label} JSON: {path}: {exc}") from exc
    if not isinstance(obj, dict):
        raise Refusal(f"{label} JSON is not an object: {path}")
    return obj


def _write_json_exclusive(path: Path, obj: Mapping[str, Any]) -> None:
    sp._write_exclusive(path, sp._json_text(dict(obj)))


def _assert_no_symlink_components(path: Path) -> None:
    try:
        si._assert_no_symlink_components(path)
    except ValueError as exc:
        raise Refusal(str(exc)) from exc


def _assert_real_dir(path: Path, label: str) -> dict[str, Any]:
    path = _abs(path)
    _assert_no_symlink_components(path)
    if path.is_symlink() or not path.is_dir() or path.resolve() != path:
        raise Refusal(f"{label} is not a real directory: {path}")
    st = path.lstat()
    if st.st_uid != os.getuid():
        raise Refusal(f"{label} owner is not current user: {path}")
    return {"path": str(path), "mode": sp._mode_text(st),
            "uid": st.st_uid, "gid": st.st_gid}


def _component_entry() -> dict[str, Any]:
    return sp._source_entry(
        COMPONENT_LEDGER,
        COMPONENT_LEDGER_SHA,
        "R94b LR24 component_05 usage ledger",
    )


def _load_components() -> dict[str, Any]:
    entry = _component_entry()
    required = set(EXPECTED_DONORS)
    mapping: dict[str, str] = {}
    with COMPONENT_LEDGER.open(encoding="utf-8", newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        fields = set(reader.fieldnames or ())
        for field in ("sample", "component_05", "type"):
            if field not in fields:
                raise Refusal(f"52run usage_ledger lacks column: {field}")
        for row in reader:
            sample = row.get("sample")
            if sample not in required:
                continue
            if sample in mapping:
                raise Refusal(f"52run usage_ledger duplicates required sample: {sample}")
            component = row.get("component_05")
            if not isinstance(component, str) or not component:
                raise Refusal(f"Empty component_05 for required sample: {sample}")
            if component != component.strip():
                raise Refusal(f"Whitespace component_05 for required sample: {sample}")
            if row.get("type") != "LR":
                raise Refusal(f"Required LR24 sample is not type LR in ledger: {sample}")
            mapping[sample] = component
    missing = sorted(required - set(mapping))
    if missing:
        raise Refusal(f"52run usage_ledger lacks required LR24 samples: {missing}")
    ordered = {sample: mapping[sample] for sample in EXPECTED_DONORS}
    return {
        "entry": entry,
        "component_05": ordered,
        "count": len(ordered),
        "distinct_count": len(set(ordered.values())),
        "binding_sha256": _digest(
            [[sample, ordered[sample]] for sample in EXPECTED_DONORS]
        ),
    }


def _source_entries() -> dict[str, list[dict[str, Any]] | dict[str, Any]]:
    modules = []
    for role, path, expected in PINNED_MODULE_SPECS:
        modules.append(sp._source_entry(path, expected, role))
    return {
        "modules": modules,
        "component_ledger": _component_entry(),
        "cp_binary": sp._source_entry(CP_PATH, CP_SHA, "cp_binary"),
        "time_wrapper": sp._source_entry(
            TIME_PATH, TIME_SHA, "time_wrapper", allow_root=True
        ),
    }


def _freeze_entry() -> dict[str, Any]:
    return sp._source_entry(FREEZE, FREEZE_SHA, "training_freeze")


def _load_freeze() -> dict[str, Any]:
    entry = _freeze_entry()
    freeze = _read_json_file(FREEZE, "training_freeze")
    coarse = freeze.get("coarse_grid")
    if not isinstance(coarse, Mapping):
        raise Refusal("Training freeze has no coarse_grid object")
    if list(coarse.get("Ne", [])) != list(EXPECTED_NE):
        raise Refusal("Training freeze N_e grid differs from the R94 contract")
    if list(coarse.get("mutation", [])) != list(EXPECTED_MU):
        raise Refusal("Training freeze mutation grid differs from the R94 contract")
    pilot = freeze.get("first_pilot_corners")
    if not isinstance(pilot, Mapping):
        raise Refusal("Training freeze has no first_pilot_corners object")
    if list(pilot.get("Ne", [])) != list(CORNER_NE):
        raise Refusal("Training freeze first_pilot_corners N_e differs")
    if list(pilot.get("mutation", [])) != list(CORNER_MU):
        raise Refusal("Training freeze first_pilot_corners mutation differs")
    if freeze.get("seed") != SEED:
        raise Refusal("Training freeze seed differs from the frozen seed")
    return freeze


def _parse_ids(text: str) -> list[str]:
    lines = text.splitlines()
    if len(lines) != PARAMETER_CONTRACT[0]:
        raise Refusal("R92 donors.ids does not have 24 rows")
    ids = []
    for line in lines:
        parts = line.split("\t")
        if len(parts) != 3 or parts[0] != parts[1] or parts[2] != "1":
            raise Refusal("Malformed R92 donors.ids row")
        ids.append(parts[0])
    if tuple(ids) != EXPECTED_DONORS:
        raise Refusal("R92 donor order differs from the frozen LR24 donor order")
    return ids


def _parse_phase(text: str) -> dict[str, Any]:
    lines = text.splitlines()
    if len(lines) != 3 + PARAMETER_CONTRACT[0]:
        raise Refusal("R92 donors.phase row count differs")
    if lines[0] != str(PARAMETER_CONTRACT[0]):
        raise Refusal("R92 donors.phase donor count header differs")
    try:
        sites = int(lines[1])
    except ValueError as exc:
        raise Refusal("R92 donors.phase site count is invalid") from exc
    fields = lines[2].split()
    if not fields or fields[0] != "P":
        raise Refusal("R92 donors.phase position line is malformed")
    try:
        positions = [int(value) for value in fields[1:]]
    except ValueError as exc:
        raise Refusal("R92 donors.phase position is not an integer") from exc
    if sites <= 0 or len(positions) != sites:
        raise Refusal("R92 donors.phase site/position count differs")
    if any(pos <= 0 for pos in positions):
        raise Refusal("R92 donors.phase has a nonpositive position")
    if any(positions[i] >= positions[i + 1] for i in range(len(positions) - 1)):
        raise Refusal("R92 donors.phase positions are not strictly increasing")
    sequences = lines[3:]
    if len(sequences) != PARAMETER_CONTRACT[0]:
        raise Refusal("R92 donors.phase sequence count differs")
    for sequence in sequences:
        if len(sequence) != sites:
            raise Refusal("R92 donors.phase sequence length differs")
        if any(base not in "01" for base in sequence):
            raise Refusal("R92 donors.phase sequence is not complete binary homozygous")
    return {"sites": sites, "positions": positions, "sequences": sequences}


def _parse_rec(text: str, positions: Sequence[int]) -> list[float]:
    lines = text.splitlines()
    if not lines or lines[0] != "start.pos recom.rate.perbp":
        raise Refusal("R92 donors.rec header differs")
    if len(lines) - 1 != len(positions):
        raise Refusal("R92 donors.rec row count differs from phase sites")
    rec_positions = []
    rates = []
    for line in lines[1:]:
        fields = line.split()
        if len(fields) != 2:
            raise Refusal("R92 donors.rec row width differs")
        try:
            pos = int(fields[0])
            rate = float(fields[1])
        except ValueError as exc:
            raise Refusal("R92 donors.rec value is not numeric") from exc
        if not math.isfinite(rate) or rate < 0.0:
            raise Refusal("R92 donors.rec rate is invalid")
        rec_positions.append(pos)
        rates.append(rate)
    if rec_positions != list(positions):
        raise Refusal("R92 donors.rec positions differ from phase positions")
    if rates[-1] != 0.0:
        raise Refusal("R92 donors.rec lacks the frozen trailing zero rate")
    return rates


def _marker_count(text: str) -> int:
    lines = text.splitlines()
    if not lines or lines[0] != "chrom\tpos\tid\tref\talt":
        raise Refusal("R92 markers.tsv header differs")
    return len(lines) - 1


def _load_panel(input_root: Path = INPUT_ROOT) -> dict[str, Any]:
    input_root = _abs(input_root)
    input_root = _assert_real_dir(input_root, "R92 input root")["path"]
    input_root = Path(input_root)
    manifest_path = input_root / "manifest.json"
    manifest_entry = sp._source_entry(
        manifest_path, INPUT_MANIFEST_SHA, "R92 input manifest"
    )
    manifest = _read_json_file(manifest_path, "R92 input manifest")
    if manifest.get("schema") != "wheat_cp_lr24_oob_inputs_v1":
        raise Refusal("R92 manifest schema differs")
    if manifest.get("status") != "complete":
        raise Refusal("R92 input manifest is not complete")
    if manifest.get("cp_invoked") is not False or manifest.get("fs_invoked") is not False:
        raise Refusal("R92 manifest records an invoked executables flag")
    if Path(str(manifest.get("output_root"))) != input_root:
        raise Refusal("R92 manifest output_root differs")
    if manifest.get("cp_binary_sha256") != CP_SHA:
        raise Refusal("R92 manifest CP binary hash differs")
    if tuple(manifest.get("window_order", [])) != EXPECTED_WINDOWS:
        raise Refusal("R92 manifest window order differs from the R94 closure")
    if manifest.get("window_count") != 15:
        raise Refusal("R92 manifest window_count is not 15")
    if manifest.get("available_window_count") != 15:
        raise Refusal("R92 manifest available_window_count is not 15")
    if manifest.get("mac2_gate_pass_count") != 15:
        raise Refusal("R92 manifest MAC2 gate count is not 15")
    consistency = manifest.get("first_three_legacy_consistency")
    if not isinstance(consistency, Mapping) or consistency.get("all_consistent") is not True:
        raise Refusal("R92 first-three legacy consistency is not all true")
    rows = {row.get("chromosome"): row for row in manifest.get("windows", [])
            if isinstance(row, Mapping)}
    if set(rows) != set(EXPECTED_WINDOWS):
        raise Refusal("R92 manifest window list differs")
    summary_sha: dict[str, str] = {}
    windows: dict[str, dict[str, Any]] = {}
    file_entries: list[dict[str, Any]] = []
    for ch in EXPECTED_WINDOWS:
        summary_path = input_root / ch / "summary.json"
        summary_entry = sp._source_entry(
            summary_path, INPUT_SUMMARY_SHA[ch], f"R92 summary {ch}"
        )
        summary_sha[ch] = summary_entry["sha256"]
        summary = _read_json_file(summary_path, f"R92 summary {ch}")
        if summary.get("schema") != "wheat_cp_lr24_oob_inputs_v1_window":
            raise Refusal(f"R92 window summary schema differs: {ch}")
        if summary.get("chromosome") != ch or summary.get("subgenome") != ch[-1]:
            raise Refusal(f"R92 window summary chromosome/subgenome differs: {ch}")
        if summary.get("status") != "available" or summary.get("gate_pass") is not True:
            raise Refusal(f"R92 window is not available and gate-passing: {ch}")
        if summary.get("source_lr24_gate_pass") is not True:
            raise Refusal(f"R92 source LR24 gate did not pass: {ch}")
        if summary.get("donor_count") != 24:
            raise Refusal(f"R92 window donor_count is not 24: {ch}")
        if summary.get("excluded_tuning_recipient_count") != 11:
            raise Refusal(f"R92 excluded tuning recipient count differs: {ch}")
        if summary.get("training_id_count") != 35:
            raise Refusal(f"R92 training_id_count differs: {ch}")
        gates = summary.get("gates")
        if not isinstance(gates, Mapping) or not gates or not all(gates.values()):
            raise Refusal(f"R92 strict gates did not all pass: {ch}")
        counts = summary.get("counts")
        if not isinstance(counts, Mapping):
            raise Refusal(f"R92 counts object missing: {ch}")
        outputs = summary.get("output_sha256")
        if not isinstance(outputs, Mapping) or set(outputs) != set(INPUT_FILE_NAMES):
            raise Refusal(f"R92 output hash set differs: {ch}")
        row = rows[ch]
        if row.get("subgenome") != ch[-1] or row.get("status") != "available":
            raise Refusal(f"R92 manifest row disagrees with summary: {ch}")
        if row.get("gate_pass") is not True or row.get("source_lr24_gate_pass") is not True:
            raise Refusal(f"R92 manifest gate flags disagree: {ch}")
        if row.get("retained_MAC2") != counts.get("retained_MAC2"):
            raise Refusal(f"R92 manifest retained_MAC2 differs: {ch}")
        entries = {}
        for name in INPUT_FILE_NAMES:
            path = input_root / ch / name
            entry = sp._source_entry(path, outputs[name], f"R92 input {ch}/{name}")
            entries[name] = entry
            file_entries.append(entry)
        ids_entry = entries["donors.ids"]
        phase_entry = entries["donors.phase"]
        rec_entry = entries["donors.rec"]
        ids_text = Path(ids_entry["path"]).read_text()
        phase_text = Path(phase_entry["path"]).read_text()
        rec_text = Path(rec_entry["path"]).read_text()
        marker_count = _marker_count(Path(entries["markers.tsv"]["path"]).read_text())
        ids = _parse_ids(ids_text)
        phase = _parse_phase(phase_text)
        rates = _parse_rec(rec_text, phase["positions"])
        sites = phase["sites"]
        if marker_count != sites:
            raise Refusal(f"R92 marker count differs from phase sites: {ch}")
        if counts.get("retained_MAC2") != sites:
            raise Refusal(f"R92 retained_MAC2 differs from phase sites: {ch}")
        if counts.get("input_MAC1") != counts.get("retained_MAC2", 0) + counts.get("removed_MAC1", -1):
            raise Refusal(f"R92 MAC count arithmetic differs: {ch}")
        first_marker = summary.get("first_marker")
        last_marker = summary.get("last_marker")
        if not isinstance(first_marker, Mapping) or first_marker.get("bp") != phase["positions"][0]:
            raise Refusal(f"R92 first_marker bp differs: {ch}")
        if not isinstance(last_marker, Mapping) or last_marker.get("bp") != phase["positions"][-1]:
            raise Refusal(f"R92 last_marker bp differs: {ch}")
        windows[ch] = {
            "chromosome": ch,
            "subgenome": ch[-1],
            "summary": summary,
            "summary_sha256": summary_sha[ch],
            "summary_entry": summary_entry,
            "sites": sites,
            "positions": phase["positions"],
            "sequences": phase["sequences"],
            "rates": rates,
            "ids": ids,
            "input_sha256": dict(outputs),
            "input_entries": entries,
            "phase_path": str(input_root / ch / "donors.phase"),
            "ids_path": str(input_root / ch / "donors.ids"),
            "rec_path": str(input_root / ch / "donors.rec"),
        }
    if len(windows) != 15 or len(file_entries) != 60:
        raise Refusal("R92 input closure size differs")
    return {
        "root": str(input_root),
        "manifest_path": str(manifest_path),
        "manifest_entry": manifest_entry,
        "manifest_sha256": manifest_entry["sha256"],
        "manifest": manifest,
        "summary_sha256": summary_sha,
        "windows": windows,
        "input_files": file_entries,
    }


def _static_fingerprint(
    panel: Mapping[str, Any],
    freeze_entry: Mapping[str, Any],
    sources: Mapping[str, Any],
    runner_entry: Mapping[str, Any],
    plan_entry: Mapping[str, Any],
) -> dict[str, Any]:
    return {
        "input_manifest_sha256": panel["manifest_sha256"],
        "input_summary_sha256": dict(panel["summary_sha256"]),
        "freeze_sha256": freeze_entry["sha256"],
        "runner_sha256": runner_entry["sha256"],
        "source_entries": [
            {
                "path": entry["path"],
                "role": entry["role"],
                "sha256": entry["sha256"],
                "bytes": entry["bytes"],
            }
            for entry in (
                [
                    *sources["modules"],
                    sources["component_ledger"],
                    sources["cp_binary"],
                    sources["time_wrapper"],
                ]
            )
        ],
        "plan_file_sha256": plan_entry["sha256"],
    }


def _load_context(*, include_legacy: bool) -> dict[str, Any]:
    sp._check_run_root(RUN_DIR)
    panel = _load_panel()
    freeze = _load_freeze()
    freeze_entry = _freeze_entry()
    components = _load_components()
    sources = _source_entries()
    runner_entry = sp._source_entry(SCRIPT, None, "R94 runner")
    plan_entry = sp._source_entry(OOB_PLAN, None, "R94 frozen plan")
    fingerprint = _static_fingerprint(
        panel, freeze_entry, sources, runner_entry, plan_entry
    )
    context = {
        "panel": panel,
        "freeze": freeze,
        "freeze_entry": freeze_entry,
        "sources": sources,
        "components": components,
        "runner": runner_entry,
        "plan_file": plan_entry,
        "fingerprint": fingerprint,
        "legacy_reference": None,
    }
    if include_legacy:
        context["legacy_reference"] = _legacy_reference(panel, freeze)
    return context


def _forward_for_recipient(
    window: Mapping[str, Any], index: int, ne: float, mu: float
) -> tuple[float, int]:
    sequence = window["sequences"][index]
    donors = [value for i, value in enumerate(window["sequences"]) if i != index]
    target = sequence
    called = sum(base in "01" for base in target)
    value = legacy_corners.forward(
        donors, target, window["positions"], window["rates"], ne, mu
    )
    if not math.isfinite(value):
        raise Refusal("Independent forward likelihood is nonfinite")
    return float(value), called


def _legacy_reference(
    panel: Mapping[str, Any], freeze: Mapping[str, Any]
) -> dict[str, Any]:
    plan_entry = sp._source_entry(OLD_PLAN, OLD_PLAN_SHA, "legacy OOB corner plan")
    old_plan = _read_json_file(OLD_PLAN, "legacy OOB corner plan")
    summary_entry = sp._source_entry(
        OLD_CORNER_ROOT / "summary.json", OLD_SUMMARY_SHA, "legacy corner summary"
    )
    old_summary = _read_json_file(
        OLD_CORNER_ROOT / "summary.json", "legacy corner summary"
    )
    if old_plan.get("freeze_sha256") != FREEZE_SHA:
        raise Refusal("Legacy corner plan freeze hash differs")
    if tuple(old_plan.get("donors_ordered", [])) != EXPECTED_DONORS:
        raise Refusal("Legacy corner plan donor order differs")
    if old_plan.get("recipient") != OLD_RECIPIENT:
        raise Refusal("Legacy corner plan recipient differs")
    if tuple(old_plan.get("windows", [])) != PILOT_WINDOWS:
        raise Refusal("Legacy corner plan windows differ")
    old_corners = {
        (int(corner["Ne"]), float(corner["mu"]))
        for corner in old_plan.get("corners", [])
    }
    expected_corners = {(int(ne), float(mu)) for ne in CORNER_NE for mu in CORNER_MU}
    if old_corners != expected_corners:
        raise Refusal("Legacy corner plan corners differ")
    if old_summary.get("plan_sha256") != OLD_PLAN_SHA:
        raise Refusal("Legacy corner summary plan hash differs")
    if old_summary.get("CP_sha256") != CP_SHA:
        raise Refusal("Legacy corner summary CP hash differs")
    if old_summary.get("script_sha256") != LEGACY_FORWARD_SHA:
        raise Refusal("Legacy corner summary script hash differs")
    if old_summary.get("all_pass") is not True or old_summary.get("tasks") != 12:
        raise Refusal("Legacy corner summary is not all-pass with 12 tasks")
    errors: list[dict[str, Any]] = []
    official_by_cell: dict[str, float] = {}
    comparisons: list[dict[str, Any]] = []
    max_abs = 0.0
    max_per_call = 0.0
    for window in PILOT_WINDOWS:
        data = panel["windows"][window]
        recipient = OLD_RECIPIENT
        if recipient not in data["ids"]:
            raise Refusal(f"Legacy recipient is missing from R92 panel: {window}")
        index = data["ids"].index(recipient)
        target = data["sequences"][index]
        called = sum(base in "01" for base in target)
        for ne in CORNER_NE:
            for mu in CORNER_MU:
                cell_id = _cell_id(window, ne, mu)
                old = OLD_CORNER_ROOT
                em_path = old / f"{cell_id}.EMprobs.out"
                status_path = old / f"{cell_id}.status.json"
                matrix_path = old / f"{cell_id}.chunkcounts.out"
                stdout_path = old / f"{cell_id}.stdout"
                em_entry = sp._source_entry(em_path, None, f"legacy EM {cell_id}")
                status = _read_json_file(status_path, f"legacy status {cell_id}")
                matrix_entry = sp._source_entry(
                    matrix_path, None, f"legacy chunkcounts {cell_id}"
                )
                stdout_entry = sp._source_entry(
                    stdout_path, None, f"legacy stdout {cell_id}"
                )
                if status.get("recipient") != recipient:
                    raise Refusal(f"Legacy status recipient differs: {cell_id}")
                if int(status.get("Ne", -1)) != int(ne) or not math.isclose(
                    float(status.get("mu", -1.0)), float(mu), abs_tol=1e-12
                ):
                    raise Refusal(f"Legacy status parameter differs: {cell_id}")
                if status.get("validated") is not True or status.get("exit") != 0:
                    raise Refusal(f"Legacy status is not a validated zero-exit run: {cell_id}")
                if status.get("eligible_donors") != 23:
                    raise Refusal(f"Legacy status eligible donor count differs: {cell_id}")
                if int(status.get("observed_calls", -1)) != called:
                    raise Refusal(f"Legacy status observed call count differs: {cell_id}")
                if status.get("EM_sha256") != em_entry["sha256"]:
                    raise Refusal(f"Legacy EM hash differs: {cell_id}")
                if status.get("matrix_sha256") != matrix_entry["sha256"]:
                    raise Refusal(f"Legacy matrix hash differs: {cell_id}")
                if status.get("stdout_sha256") != stdout_entry["sha256"]:
                    raise Refusal(f"Legacy stdout hash differs: {cell_id}")
                values, _ = _parse_ordered_empar(
                    Path(em_entry["path"]).read_text(), [recipient], ne, mu
                )
                official_value = values[recipient]
                if abs(official_value - float(status["official_logL"])) > 1e-12:
                    raise Refusal(f"Legacy status official logL differs: {cell_id}")
                forward, _ = _forward_for_recipient(data, index, ne, mu)
                difference = abs(forward - official_value)
                per_call = difference / called
                max_abs = max(max_abs, difference)
                max_per_call = max(max_per_call, per_call)
                item = {
                    "cell_id": cell_id,
                    "window": window,
                    "Ne": int(ne),
                    "mu": float(mu),
                    "recipient": recipient,
                    "observed_calls": called,
                    "official_log_likelihood": official_value,
                    "independent_forward": forward,
                    "abs_difference": difference,
                    "per_call_difference": per_call,
                }
                comparisons.append(item)
                official_by_cell[cell_id] = official_value
                if not (difference <= FORWARD_ABS_TOL and per_call <= FORWARD_CALL_TOL):
                    errors.append({
                        "cell_id": cell_id,
                        "kind": "legacy_forward",
                        "abs_difference": difference,
                        "per_call_difference": per_call,
                    })
    if len(comparisons) != 12 or len(official_by_cell) != 12:
        raise Refusal("Legacy corner comparison count differs")
    return {
        "all_pass": not errors,
        "errors": errors,
        "tasks": len(comparisons),
        "recipient": OLD_RECIPIENT,
        "max_abs_difference": max_abs,
        "max_per_call_difference": max_per_call,
        "plan_sha256": plan_entry["sha256"],
        "summary_sha256": summary_entry["sha256"],
        "official_by_cell": official_by_cell,
        "comparisons": comparisons,
        "limits": "Legacy single-recipient corners; target contributes to MAC2 "
                  "ascertainment and this is an internal comparator, not an "
                  "independent prediction.",
    }


def _cell_id(window: str, ne: int | float, mu: float) -> str:
    value = float(ne)
    ne_token = str(int(value)) if value.is_integer() else official._param_text(value)
    return f"{window}_n{ne_token}_m{_mu_token(mu)}"


def _mu_token(value: float) -> str:
    return str(float(value)).replace(".", "p").replace("-", "m")


def _all_cell_pairs(freeze: Mapping[str, Any]) -> list[tuple[str, int, float]]:
    pairs = []
    for window in EXPECTED_WINDOWS:
        for ne in freeze["coarse_grid"]["Ne"]:
            for mu in freeze["coarse_grid"]["mutation"]:
                pairs.append((window, int(ne), float(mu)))
    return pairs


def _pilot_cell_pairs(freeze: Mapping[str, Any]) -> list[tuple[str, int, float]]:
    pairs = []
    for window in PILOT_WINDOWS:
        for ne in freeze["first_pilot_corners"]["Ne"]:
            for mu in freeze["first_pilot_corners"]["mutation"]:
                pairs.append((window, int(ne), float(mu)))
    return pairs


def _remaining_cell_pairs(freeze: Mapping[str, Any]) -> list[tuple[str, int, float]]:
    pilot = set(_pilot_cell_pairs(freeze))
    return [pair for pair in _all_cell_pairs(freeze) if pair not in pilot]


def _stage_pairs(stage: str, freeze: Mapping[str, Any]) -> list[tuple[str, int, float]]:
    if stage == "pilot":
        return _pilot_cell_pairs(freeze)
    if stage == "remaining":
        return _remaining_cell_pairs(freeze)
    raise Refusal(f"Unknown stage: {stage}")


def _expected_argv(
    cp_path: Path,
    window: Mapping[str, Any],
    ne: float,
    mu: float,
    prefix: Path,
) -> list[str]:
    return [
        str(cp_path),
        "cp",
        "-j",
        "-a",
        "0",
        "0",
        "-i",
        "0",
        "-n",
        official._param_text(float(ne)),
        "-M",
        official._param_text(float(mu)),
        "-s",
        "0",
        "-S",
        str(SEED),
        "-g",
        str(window["phase_path"]),
        "-t",
        str(window["ids_path"]),
        "-r",
        str(window["rec_path"]),
        "-o",
        str(prefix),
    ]


def _make_cell_record(
    stage: str,
    index: int,
    window_name: str,
    ne: int,
    mu: float,
    window: Mapping[str, Any],
    stage_root: Path,
    *,
    cp_path: Path = CP_PATH,
    cp_sha: str = CP_SHA,
    time_path: Path = TIME_PATH,
    time_sha: str = TIME_SHA,
    runner_sha: str | None = None,
) -> dict[str, Any]:
    cell_id = _cell_id(window_name, ne, mu)
    cell_dir = stage_root / "cells" / cell_id
    prefix = cell_dir / "run"
    argv = _expected_argv(cp_path, window, ne, mu, prefix)
    if len(argv) != 24:
        raise Refusal("R94 all-versus-all argv must have 24 tokens")
    if argv[3:8] != ["-a", "0", "0", "-i", "0"]:
        raise Refusal("R94 argv is not -a 0 0 -i 0")
    if argv[8] != "-n" or argv[10] != "-M" or argv[12] != "-s" or argv[14] != "-S":
        raise Refusal("R94 argv fixed-parameter shape differs")
    if any(token in argv for token in ("-f", "-k", "-u", "-c")):
        raise Refusal("R94 argv contains a forbidden mode flag")
    time_argv = [str(time_path), "-v", *argv]
    return {
        "format": CELL_FORMAT,
        "stage": stage,
        "index": index,
        "cell_id": cell_id,
        "window": window_name,
        "subgenome": window_name[-1],
        "Ne": int(ne),
        "mu": float(mu),
        "ne_text": official._param_text(float(ne)),
        "mu_text": official._param_text(float(mu)),
        "stage_root": str(stage_root),
        "cell_dir": str(cell_dir),
        "prefix": str(prefix),
        "argv": argv,
        "argv_sha256": _argv_digest(argv),
        "time_argv": time_argv,
        "time_argv_sha256": _argv_digest(time_argv),
        "command": shlex.join(time_argv),
        "stdout_path": str(cell_dir / "stdout.log"),
        "status_path": str(cell_dir / "status.json"),
        "run_cwd": str(RUN_DIR),
        "input_sha256": dict(window["input_sha256"]),
        "input_paths": {
            name: entry["path"] for name, entry in window["input_entries"].items()
        },
        "input_summary_sha256": window["summary_sha256"],
        "marker_count": window["sites"],
        "recipient_count": PARAMETER_CONTRACT[0],
        "effective_donor_count": PARAMETER_CONTRACT[2],
        "seed": SEED,
        "cp_binary_path": str(cp_path),
        "cp_binary_sha256": cp_sha,
        "time_binary_path": str(time_path),
        "time_binary_sha256": time_sha,
        "runner_sha256": runner_sha,
        "expected_outputs": [
            {"suffix": suffix, "path": str(prefix) + suffix}
            for suffix in CP_OUTPUT_SUFFIXES
        ],
        "limits": {
            "single_core": True,
            "address_space_bytes": STAGE_CP_ADDRESS_SPACE_BYTES,
            "timeout_seconds": STAGE_CP_LIMIT_SECONDS,
        },
    }


def _cell_records(
    stage: str,
    root: Path,
    context: Mapping[str, Any],
) -> list[dict[str, Any]]:
    pairs = _stage_pairs(stage, context["freeze"])
    all_pairs = _all_cell_pairs(context["freeze"])
    pilot_pairs = _pilot_cell_pairs(context["freeze"])
    if len(all_pairs) != 300 or len(set(all_pairs)) != 300:
        raise Refusal("R94 full grid is not 300 unique cells")
    if len(pilot_pairs) != 12 or len(set(pilot_pairs)) != 12:
        raise Refusal("R94 pilot is not 12 unique cells")
    if set(pilot_pairs) - set(all_pairs):
        raise Refusal("R94 pilot cells are not inside the full grid")
    if len(pairs) != STAGE_COUNTS[stage]:
        raise Refusal(f"R94 stage {stage} cell count differs")
    records = []
    for index, (window_name, ne, mu) in enumerate(pairs, start=1):
        window = dict(context["panel"]["windows"][window_name])
        records.append(
            _make_cell_record(
                stage,
                index,
                window_name,
                ne,
                mu,
                window,
                root,
                cp_path=CP_PATH,
                cp_sha=CP_SHA,
                time_path=TIME_PATH,
                time_sha=TIME_SHA,
                runner_sha=context["runner"]["sha256"],
            )
        )
    return records


def _stage_plan(
    stage: str,
    root: Path,
    context: Mapping[str, Any],
    pilot_reference: Mapping[str, Any] | None = None,
) -> dict[str, Any]:
    cells = _cell_records(stage, root, context)
    payload: dict[str, Any] = {
        "format": STAGE_FORMAT,
        "analysis_step": "R94b",
        "stage": stage,
        "stage_root": str(root),
        "generated_utc": _utc(),
        "cell_count": len(cells),
        "total_grid_cells": 300,
        "pilot_cell_count": 12,
        "remaining_cell_count": 288,
        "cells_sha256": _digest([cell["cell_id"] for cell in cells]),
        "fingerprint": context["fingerprint"],
        "script": context["runner"],
        "plan_file": context["plan_file"],
        "input": {
            "root": context["panel"]["root"],
            "manifest": context["panel"]["manifest_entry"],
            "summary_sha256": context["panel"]["summary_sha256"],
        },
        "freeze": context["freeze_entry"],
        "sources": context["sources"],
        "grid": {
            "Ne": list(EXPECTED_NE),
            "mu": list(EXPECTED_MU),
            "windows": list(EXPECTED_WINDOWS),
            "mode": "all-versus-all -a 0 0; 24 recipients/donors with self "
                    "excluded, 23 effective donor haplotypes",
            "seed": SEED,
            "fixed_iteration": 0,
            "argv_tokens": 24,
        },
        "evaluation_reference": {
            "selection": context["freeze"]["selection"],
            "scoring_engine": "lr24_oob_score.score_oob",
            "scoring_engine_path": str(SCORE_SCRIPT),
            "scoring_engine_sha256": SCORE_SHA,
            "scoring_evaluator_implemented": True,
            "actual_likelihood_scoring_executed": False,
            "adapter_function": "evaluate_frozen_selection",
            "sg_independent": True,
            "cross_sg_consensus_required": False,
            "component_05_source": context["components"]["entry"],
            "component_05": context["components"]["component_05"],
            "component_05_count": context["components"]["count"],
            "component_05_distinct_count": context["components"]["distinct_count"],
            "component_05_binding_sha256": context["components"]["binding_sha256"],
            "minimum_components": lrs.MIN_COMPONENTS,
            "near_tie_margin_nats_per_snp": lrs.MARGIN,
            "margin_rule": "strict top-second gap > 0.001; equality is near_tie",
            "leave_one_window_required": f"{lrs.MIN_SAME_WINDOWS}/5",
            "leave_one_recipient_required": (
                f"{lrs.MIN_SAME_RECIPIENTS}/{lrs.N_PEOPLE}"
            ),
            "leave_one_component_reported_but_not_gated": True,
            "pilot_only": stage == "pilot",
        },
        "resources": {
            "single_core": True,
            "address_space_bytes": STAGE_CP_ADDRESS_SPACE_BYTES,
            "timeout_seconds": STAGE_CP_LIMIT_SECONDS,
            "thread_env": dict(official.THREAD_ENV),
        },
        "storage": {
            "max_stage_bytes": MAX_STAGE_BYTES,
            "reserve_bytes": STAGE_RESERVE_BYTES,
            "free_space_floor_bytes": FREE_SPACE_FLOOR_BYTES,
        },
        "policy": {
            "requires_explicit_execute": True,
            "fresh_stage_root_required": True,
            "auto_expansion": False,
            "stop_on_first_error": True,
            "retain_all_raw_outputs": True,
            "pilot_only_12": stage == "pilot",
            "remaining_only_288": stage == "remaining",
        },
        "limits": "LR24-only training OOB; target contributes to MAC2; not "
                  "independent validation; no chr6/chr7, protected samples, "
                  "k/c, CL/joint selection, or FS non-CP runs.",
        "cells": cells,
    }
    if stage == "pilot":
        payload["verification_requirement"] = {
            "independent_forward_all_recipients": True,
            "legacy_single_recipient_corners": True,
            "required_before_remaining": True,
        }
    if stage == "remaining":
        if pilot_reference is not None:
            payload["pilot_reuse"] = dict(pilot_reference)
    return payload


def _pilot_reference(root: Path = PILOT_ROOT) -> dict[str, Any]:
    _validate_existing_stage_root(root, RUN_DIR, "oob_pilot_v1")
    plan_path = root / "plan.json"
    summary_path = root / "summary.json"
    verification_path = root / "verification.json"
    plan = _read_json_file(plan_path, "pilot plan")
    summary = _read_json_file(summary_path, "pilot summary")
    verification = _read_json_file(verification_path, "pilot verification")
    if plan.get("format") != STAGE_FORMAT or plan.get("stage") != "pilot":
        raise Refusal("Pilot plan stage differs")
    if summary.get("format") != STAGE_FORMAT or summary.get("status") != "PASSED":
        raise Refusal("Pilot summary is not PASSED")
    if verification.get("format") != VERIFICATION_FORMAT or verification.get("all_pass") is not True:
        raise Refusal("Pilot verification is not all-pass")
    plan_sha = si.sha256_file(plan_path)
    summary_sha = si.sha256_file(summary_path)
    verification_sha = si.sha256_file(verification_path)
    if summary.get("plan_sha256") != plan_sha:
        raise Refusal("Pilot summary plan hash differs")
    if summary.get("verification_sha256") != verification_sha:
        raise Refusal("Pilot summary verification hash differs")
    if summary.get("cell_count") != 12 or summary.get("validated_cells") != 12:
        raise Refusal("Pilot summary cell counts differ")
    if plan.get("cell_count") != 12 or verification.get("cell_count") != 12:
        raise Refusal("Pilot plan/verification cell counts differ")
    return {
        "root": str(root),
        "plan_sha256": plan_sha,
        "summary_sha256": summary_sha,
        "verification_sha256": verification_sha,
        "cell_count": 12,
        "cell_ids": [cell["cell_id"] for cell in plan["cells"]],
    }


def _pilot_clearance(context: Mapping[str, Any]) -> dict[str, Any]:
    reference = _pilot_reference(PILOT_ROOT)
    plan_path = PILOT_ROOT / "plan.json"
    plan = _read_json_file(plan_path, "pilot plan")
    summary = _read_json_file(PILOT_ROOT / "summary.json", "pilot summary")
    if plan.get("fingerprint") != context["fingerprint"]:
        raise Refusal("Pilot plan source fingerprint differs from current context")
    if summary.get("fingerprint") != context["fingerprint"]:
        raise Refusal("Pilot summary source fingerprint differs from current context")
    for cell in plan["cells"]:
        _verify_cell_evidence(cell)
    return reference


def _verify_cell_evidence(record: Mapping[str, Any]) -> dict[str, Any]:
    cell_dir = Path(record["cell_dir"])
    status_path = Path(record["status_path"])
    status = _read_json_file(status_path, f"cell status {record['cell_id']}")
    if status.get("format") != CELL_FORMAT or status.get("stage") != record["stage"]:
        raise Refusal(f"Cell status format/stage differs: {record['cell_id']}")
    if status.get("cell_id") != record["cell_id"] or status.get("status") != "VALIDATED":
        raise Refusal(f"Cell status is not validated: {record['cell_id']}")
    if status.get("validated") is not True:
        raise Refusal(f"Cell status validation flag differs: {record['cell_id']}")
    expected_names = {Path(entry["path"]).name for entry in status.get("output_files", [])}
    current_names = {path.name for path in cell_dir.iterdir() if path.name != "status.json"}
    if expected_names != current_names:
        raise Refusal(f"Cell raw output set changed: {record['cell_id']}")
    for entry in status.get("output_files", []):
        path = Path(entry["path"])
        current = sp._source_entry(path, None, f"raw output {record['cell_id']}/{path.name}")
        if current["sha256"] != entry["sha256"] or current["bytes"] != entry["bytes"]:
            raise Refusal(f"Cell raw output changed: {record['cell_id']}/{path.name}")
    stdout_entry = [
        entry for entry in status.get("output_files", [])
        if Path(entry["path"]).name == "stdout.log"
    ]
    if len(stdout_entry) != 1 or stdout_entry[0].get("sha256") != status.get("stdout_sha256"):
        raise Refusal(f"Cell stdout hash differs: {record['cell_id']}")
    return status


def _parse_ordered_empar(
    text: str,
    recipients: Sequence[str],
    ne: float,
    mu: float,
) -> tuple[dict[str, float], dict[str, dict[str, str]]]:
    values, raw = official._parse_emprob(text, recipients, ne, mu)
    lines = text.splitlines()
    expected_headers = [f"EMPAR for {iid}" for iid in recipients]
    headers = lines[0::2]
    if headers != expected_headers:
        raise Refusal("Official EMPAR recipient order differs")
    return values, raw


def _parse_chunkcounts(text: str, donors: Sequence[str], recipients: Sequence[str]) -> dict[str, Any]:
    parsed = sp._strict_chunkcounts(text, donors, recipients)
    if parsed["shape"] != [PARAMETER_CONTRACT[0], PARAMETER_CONTRACT[0]]:
        raise Refusal("Official chunkcounts shape is not 24x24")
    lines = text.splitlines()
    rows = [line.split() for line in lines[1:]]
    for index, row in enumerate(rows):
        try:
            diagonal = float(row[index + 1])
        except (IndexError, ValueError) as exc:
            raise Refusal("Official chunkcounts diagonal is invalid") from exc
        if diagonal != 0.0:
            raise Refusal("Official chunkcounts self count is not zero")
    return parsed


def _load_new_outputs(record: Mapping[str, Any]) -> dict[str, Any]:
    prefix = Path(record["prefix"])
    values, raw = _parse_ordered_empar(
        Path(str(prefix) + ".EMprobs.out").read_text(),
        EXPECTED_DONORS,
        float(record["Ne"]),
        float(record["mu"]),
    )
    chunk = _parse_chunkcounts(
        Path(str(prefix) + ".chunkcounts.out").read_text(),
        EXPECTED_DONORS,
        EXPECTED_DONORS,
    )
    return {
        "empar": values,
        "empar_raw": raw,
        "chunkcounts": chunk,
    }


def _validate_cell_outputs(record: Mapping[str, Any]) -> dict[str, Any]:
    prefix = Path(record["prefix"])
    for suffix in CP_OUTPUT_SUFFIXES:
        path = Path(str(prefix) + suffix)
        sp._assert_real_file(path, f"CP raw output {record['cell_id']}{suffix}")
    outputs = _load_new_outputs(record)
    stdout_path = Path(record["stdout_path"])
    sp._assert_real_file(stdout_path, f"CP stdout {record['cell_id']}")
    stdout_text = stdout_path.read_text()
    parsed_stdout = official._parse_stdout(
        stdout_text,
        record["argv"],
        PARAMETER_CONTRACT[0],
        PARAMETER_CONTRACT[0],
        float(record["Ne"]),
        float(record["mu"]),
    )
    try:
        resources = sp._parse_resources(stdout_text)
    except Exception as exc:
        raise Refusal(f"GNU time resource parse failed: {exc}") from exc
    if resources["exit_status"] != 0:
        raise Refusal("GNU time reports nonzero exit status")
    return {
        "stdout": parsed_stdout,
        "resources": resources,
        "empar": outputs["empar"],
        "empar_raw": outputs["empar_raw"],
        "chunkcounts": outputs["chunkcounts"],
    }


def _scan_cell_files(cell_dir: Path, *, exclude_status: bool) -> list[dict[str, Any]]:
    files = []
    for path in sorted(cell_dir.iterdir()):
        if exclude_status and path.name == "status.json":
            continue
        if path.is_symlink():
            raise Refusal(f"Cell contains a symlink: {path}")
        if not path.is_file() or path.resolve() != path:
            raise Refusal(f"Cell contains a non-regular entry: {path}")
        entry = sp._source_entry(path, None, f"cell raw output {path.name}")
        files.append({
            "name": path.name,
            "path": str(path),
            "sha256": entry["sha256"],
            "bytes": entry["bytes"],
            "mode": entry["mode"],
        })
    return files


def _verify_input_files(record: Mapping[str, Any]) -> None:
    for name, expected in record["input_sha256"].items():
        path = Path(record["input_paths"][name])
        entry = sp._source_entry(path, expected, f"input {name}")
        if entry["sha256"] != expected:
            raise Refusal(f"Input hash changed before cell: {path}")


def _check_space(
    stage_root: Path, reserve: int = STAGE_RESERVE_BYTES
) -> dict[str, Any]:
    stage_root = _abs(stage_root)
    probe = stage_root if stage_root.exists() else stage_root.parent
    if not probe.is_dir():
        raise OSError(f"Space probe is not a directory: {probe}")
    used = _tree_bytes(stage_root) if stage_root.is_dir() else 0
    free = shutil.disk_usage(probe).free
    if used + reserve > MAX_STAGE_BYTES:
        raise OSError(
            f"Stage output cap would be exceeded: used={used} reserve={reserve} "
            f"cap={MAX_STAGE_BYTES}"
        )
    if free < FREE_SPACE_FLOOR_BYTES + reserve:
        raise OSError(
            f"Free space below the 1 TiB floor: free={free} reserve={reserve}"
        )
    return {
        "stage": str(stage_root),
        "stage_used_bytes": used,
        "reserve_bytes": reserve,
        "disk_free_bytes": free,
        "max_stage_bytes": MAX_STAGE_BYTES,
        "free_floor_bytes": FREE_SPACE_FLOOR_BYTES,
    }


def _tree_bytes(root: Path) -> int:
    if not root.exists():
        return 0
    total = 0
    for path in root.rglob("*"):
        if path.is_symlink():
            raise OSError(f"Output tree contains a symlink: {path}")
        if path.is_file():
            total += path.stat().st_size
    return total


def _space_evidence(root: Path) -> dict[str, Any]:
    return _check_space(root)


def _validate_fresh_stage_root(
    stage_root: Path, run_root: Path, expected_name: str
) -> Path:
    info = sp._check_run_root(run_root)
    stage_root = _abs(stage_root)
    _assert_no_symlink_components(stage_root)
    if stage_root != Path(info["path"]) / expected_name:
        raise Refusal(f"Stage root must be exactly {expected_name}: {stage_root}")
    if stage_root.exists() or stage_root.is_symlink():
        raise FileExistsError(f"Fresh stage root required: {stage_root}")
    return stage_root


def _create_fresh_stage_root(stage_root: Path) -> Path:
    stage_root = _abs(stage_root)
    _assert_no_symlink_components(stage_root)
    if stage_root.exists() or stage_root.is_symlink():
        raise FileExistsError(f"Fresh stage root required: {stage_root}")
    os.mkdir(stage_root, 0o700)
    os.chmod(stage_root, 0o700)
    return stage_root


def _create_fresh_cell_dir(cell_dir: Path) -> Path:
    cell_dir = _abs(cell_dir)
    _assert_no_symlink_components(cell_dir)
    if cell_dir.exists() or cell_dir.is_symlink():
        raise FileExistsError(f"Fresh cell directory required: {cell_dir}")
    sp._make_dir(cell_dir.parent)
    os.mkdir(cell_dir, 0o700)
    os.chmod(cell_dir, 0o700)
    return cell_dir


def _validate_existing_stage_root(
    stage_root: Path, run_root: Path, expected_name: str
) -> Path:
    info = sp._check_run_root(run_root)
    stage_root = _abs(stage_root)
    _assert_no_symlink_components(stage_root)
    if stage_root != Path(info["path"]) / expected_name:
        raise Refusal(f"Stage root must be exactly {expected_name}: {stage_root}")
    if stage_root.is_symlink() or not stage_root.is_dir() or stage_root.resolve() != stage_root:
        raise Refusal(f"Stage root is not a real directory: {stage_root}")
    st = stage_root.lstat()
    if st.st_uid != os.getuid() or stat.S_IMODE(st.st_mode) != 0o700:
        raise Refusal(f"Stage root owner or mode differs: {stage_root}")
    return stage_root


def _sg_windows(sg: str) -> tuple[str, ...]:
    if sg not in SG_NAMES:
        raise Refusal(f"Unknown subgenome stratum: {sg}")
    windows = tuple(window for window in EXPECTED_WINDOWS if window[-1] == sg)
    if len(windows) != 5:
        raise Refusal(f"Subgenome stratum does not have five windows: {sg}")
    return windows


def _observed_cell_value(entry: Any, label: str) -> tuple[float, int]:
    if not isinstance(entry, Mapping):
        raise Refusal(f"Missing or malformed frozen observation: {label}")
    log_likelihood = entry.get("log_likelihood")
    observed = entry.get("observed_markers")
    if isinstance(log_likelihood, bool) or not isinstance(log_likelihood, (int, float)):
        raise Refusal(f"Frozen log likelihood is not numeric: {label}")
    if isinstance(observed, bool) or not isinstance(observed, int):
        raise Refusal(f"Frozen observed marker count is not an integer: {label}")
    if observed <= 0:
        raise Refusal(f"Frozen observed marker count is nonpositive: {label}")
    value = float(log_likelihood)
    if not math.isfinite(value):
        raise Refusal(f"Frozen log likelihood is nonfinite: {label}")
    return value, int(observed)


def _observations_to_score_cells(
    sg: str,
    observations: Mapping[tuple[str, int, float], Any],
) -> list[dict[str, Any]]:
    windows = _sg_windows(sg)
    cells: list[dict[str, Any]] = []
    for window in windows:
        for ne in EXPECTED_NE:
            for mu in EXPECTED_MU:
                key = (window, int(ne), float(mu))
                cell = observations.get(key)
                if not isinstance(cell, Mapping):
                    raise Refusal(f"Frozen scoring cell missing: {window} Ne={ne} mu={mu}")
                likelihoods: list[float] = []
                observed_counts: list[int] = []
                for recipient in EXPECTED_DONORS:
                    value, observed = _observed_cell_value(
                        cell.get(recipient),
                        f"{window}/{recipient}/Ne={ne}/mu={mu}",
                    )
                    likelihoods.append(value)
                    observed_counts.append(observed)
                if len(set(observed_counts)) != 1:
                    raise Refusal(
                        "observed_markers must be identical across all 24 recipients "
                        f"in {window} Ne={ne} mu={mu}"
                    )
                cells.append(
                    {
                        "window": window,
                        "ne": float(ne),
                        "mu": float(mu),
                        "ids": list(EXPECTED_DONORS),
                        "logL": likelihoods,
                        "observed_snps": observed_counts[0],
                    }
                )
    return cells


def evaluate_frozen_selection(
    observations: Mapping[tuple[str, int, float], Any],
    component_05: Mapping[str, str],
) -> dict[str, Any]:
    """Thin per-subgenome adapter over ``lr24_oob_score.score_oob``.

    No threshold, ranking, deletion, or tie rule is implemented here.  Each A,
    B, and D stratum is sent separately to the sole authoritative scorer and is
    accepted or rejected independently.  There is no cross-subgenome shared
    parameter requirement and no automatic fine-grid or c-calibration step.
    """
    if not isinstance(observations, Mapping):
        raise Refusal("Frozen observations must be a mapping")
    if not isinstance(component_05, Mapping):
        raise Refusal("component_05 must be a mapping")
    sg_results: dict[str, Any] = {}
    for sg in SG_NAMES:
        cells = _observations_to_score_cells(sg, observations)
        try:
            report = lrs.score_oob(cells, dict(component_05))
        except ValueError as exc:
            raise Refusal(f"score_oob rejected subgenome {sg}: {exc}") from exc
        if not isinstance(report, Mapping):
            raise Refusal(f"score_oob returned a non-mapping for {sg}")
        sg_results[sg] = report
    accepted_by_sg = {
        sg: bool(sg_results[sg].get("accepted")) for sg in SG_NAMES
    }
    winners_by_sg = {}
    for sg in SG_NAMES:
        winner = sg_results[sg].get("winner")
        if not isinstance(winner, Mapping):
            raise Refusal(f"score_oob returned no winner record for {sg}")
        winners_by_sg[sg] = {
            "Ne": float(winner["ne"]),
            "mu": float(winner["mu"]),
            "accepted": bool(winner["accepted"]),
            "gap_to_second": float(winner["gap_to_second"]),
        }
    return {
        "format": EVALUATION_FORMAT,
        "analysis_step": "R94b",
        "scoring_engine": {
            "module": "lr24_oob_score",
            "function": "score_oob",
            "path": str(SCORE_SCRIPT),
            "sha256": SCORE_SHA,
        },
        "sg_independent": True,
        "cross_sg_consensus_required": False,
        "no_shared_parameter_required_across_sg": True,
        "accepted_by_sg": accepted_by_sg,
        "winners_by_sg": winners_by_sg,
        "any_sg_accepted": any(accepted_by_sg.values()),
        "sg_results": sg_results,
        "automatic_next_step": None,
        "fine_grid_started": False,
        "c_calibration_started": False,
        "limits": "Training LR24 OOB only; target contributes to MAC2 "
                  "ascertainment and this is not independent validation. "
                  "No chr6/chr7, protected samples, k/c, CL/joint, FS non-CP, "
                  "fine grid, or c calibration contributes. Subgenome strata "
                  "are reported independently; no shared parameter is required.",
    }


def _load_stage_for_score(
    stage: str,
    root: Path,
    context: Mapping[str, Any],
) -> dict[str, Any]:
    """Validate one completed stage and read all of its raw output values."""
    if stage not in STAGE_ORDER:
        raise Refusal(f"Unknown scoring stage: {stage}")
    _validate_existing_stage_root(root, RUN_DIR, root.name)
    plan_path = root / "plan.json"
    summary_path = root / "summary.json"
    plan = _read_json_file(plan_path, f"{stage} plan")
    summary = _read_json_file(summary_path, f"{stage} summary")
    count = STAGE_COUNTS[stage]
    if plan.get("format") != STAGE_FORMAT or plan.get("analysis_step") != "R94b":
        raise Refusal(f"{stage} plan format/step differs")
    if plan.get("stage") != stage or plan.get("stage_root") != str(root):
        raise Refusal(f"{stage} plan root differs")
    if summary.get("format") != STAGE_FORMAT or summary.get("analysis_step") != "R94b":
        raise Refusal(f"{stage} summary format/step differs")
    if summary.get("stage") != stage or summary.get("status") != "PASSED":
        raise Refusal(f"{stage} summary is not PASSED")
    if plan.get("fingerprint") != context["fingerprint"]:
        raise Refusal(f"{stage} plan fingerprint differs from current context")
    if summary.get("fingerprint") != context["fingerprint"]:
        raise Refusal(f"{stage} summary fingerprint differs from current context")
    if plan.get("cell_count") != count or len(plan.get("cells", [])) != count:
        raise Refusal(f"{stage} plan cell count differs")
    if (
        summary.get("planned_cells") != count
        or summary.get("cell_count") != count
        or summary.get("completed_cells") != count
        or summary.get("validated_cells") != count
    ):
        raise Refusal(f"{stage} summary completion/validation counts differ")
    plan_sha = si.sha256_file(plan_path)
    if summary.get("plan_sha256") != plan_sha:
        raise Refusal(f"{stage} summary plan hash differs")
    if summary.get("cells_sha256") != plan.get("cells_sha256"):
        raise Refusal(f"{stage} summary cells hash differs")
    if (
        plan.get("script") != context["runner"]
        or summary.get("script") != context["runner"]
    ):
        raise Refusal(f"{stage} runner hash differs from current runner")
    if (
        plan.get("input") != summary.get("input")
        or plan.get("input") != {
            "root": context["panel"]["root"],
            "manifest": context["panel"]["manifest_entry"],
            "summary_sha256": context["panel"]["summary_sha256"],
        }
    ):
        raise Refusal(f"{stage} input binding differs")
    evaluation = plan.get("evaluation_reference", {})
    if evaluation.get("scoring_engine_sha256") != SCORE_SHA:
        raise Refusal(f"{stage} plan is not bound to the authoritative scorer")
    if (
        evaluation.get("component_05_binding_sha256")
        != context["components"]["binding_sha256"]
    ):
        raise Refusal(f"{stage} plan component_05 binding differs")
    expected_cells = _cell_records(stage, root, context)
    if plan.get("cells") != expected_cells:
        raise Refusal(f"{stage} plan cells differ from the current frozen cell records")
    if summary.get("cp_invoked") is not True:
        raise Refusal(f"{stage} summary does not record CP invocation")
    if summary.get("auto_expansion") is not False:
        raise Refusal(f"{stage} summary records unexpected automatic expansion")
    if stage == "pilot":
        verification_path = root / "verification.json"
        verification = _read_json_file(verification_path, "pilot verification")
        if (
            verification.get("format") != VERIFICATION_FORMAT
            or verification.get("analysis_step") != "R94b"
            or verification.get("stage") != "pilot"
            or verification.get("all_pass") is not True
            or verification.get("cell_count") != 12
        ):
            raise Refusal("Pilot verification is not R94b all-pass")
        if summary.get("verification_sha256") != si.sha256_file(verification_path):
            raise Refusal("Pilot summary verification hash differs")
    elif summary.get("pilot_reuse") is None:
        raise Refusal("Remaining summary lacks verified pilot reuse")

    rows: list[dict[str, Any]] = []
    for cell in plan["cells"]:
        _verify_cell_evidence(cell)
        _verify_input_files(cell)
        parsed = _validate_cell_outputs(cell)
        marker_count = int(cell["marker_count"])
        expected_markers = int(
            context["panel"]["windows"][cell["window"]]["sites"]
        )
        if marker_count != expected_markers:
            raise Refusal(f"Marker count differs from R92 summary: {cell['cell_id']}")
        rows.append(
            {
                "cell": cell,
                "empar": parsed["empar"],
                "marker_count": marker_count,
            }
        )
    return {
        "stage": stage,
        "root": str(root),
        "plan_path": str(plan_path),
        "summary_path": str(summary_path),
        "plan_sha256": plan_sha,
        "summary_sha256": si.sha256_file(summary_path),
        "plan": plan,
        "summary": summary,
        "rows": rows,
    }


def _collect_score_observations(
    context: Mapping[str, Any],
) -> tuple[dict[tuple[str, int, float], Any], list[dict[str, Any]]]:
    pilot = _load_stage_for_score("pilot", PILOT_ROOT, context)
    remaining = _load_stage_for_score("remaining", REMAINING_ROOT, context)
    references = [pilot, remaining]
    rows = [row for reference in references for row in reference["rows"]]
    if len(rows) != 300:
        raise Refusal(f"Complete scoring requires 300 cells, found {len(rows)}")
    observations: dict[tuple[str, int, float], Any] = {}
    for row in rows:
        cell = row["cell"]
        key = (cell["window"], int(cell["Ne"]), float(cell["mu"]))
        if key in observations:
            raise Refusal(f"Duplicate scoring cell: {key}")
        empar = row["empar"]
        observations[key] = {
            recipient: {
                "log_likelihood": float(empar[recipient]),
                "observed_markers": row["marker_count"],
            }
            for recipient in EXPECTED_DONORS
        }
    if len(observations) != 300:
        raise Refusal("Complete scoring requires 300 unique cells")
    expected = {
        (window_name, int(ne), float(mu))
        for window_name in EXPECTED_WINDOWS
        for ne in EXPECTED_NE
        for mu in EXPECTED_MU
    }
    if set(observations) != expected:
        raise Refusal("Scoring cells are not the complete frozen 15x20 grid")
    stage_refs = [
        {
            "stage": reference["stage"],
            "root": reference["root"],
            "plan_path": reference["plan_path"],
            "plan_sha256": reference["plan_sha256"],
            "summary_path": reference["summary_path"],
            "summary_sha256": reference["summary_sha256"],
            "cell_count": len(reference["rows"]),
            "plan_fingerprint": reference["plan"]["fingerprint"],
            "summary_fingerprint": reference["summary"]["fingerprint"],
        }
        for reference in references
    ]
    return observations, stage_refs


def _score_plan(
    context: Mapping[str, Any],
    stage_refs: Sequence[Mapping[str, Any]],
) -> dict[str, Any]:
    return {
        "format": SCORE_PLAN_FORMAT,
        "analysis_step": "R94b",
        "score_root": str(SCORE_ROOT),
        "generated_utc": _utc(),
        "fingerprint": context["fingerprint"],
        "script": context["runner"],
        "plan_file": context["plan_file"],
        "input": {
            "root": context["panel"]["root"],
            "manifest": context["panel"]["manifest_entry"],
            "summary_sha256": context["panel"]["summary_sha256"],
        },
        "freeze": context["freeze_entry"],
        "sources": context["sources"],
        "scoring_engine": {
            "module": "lr24_oob_score",
            "function": "score_oob",
            "path": str(SCORE_SCRIPT),
            "sha256": SCORE_SHA,
        },
        "component_05": context["components"]["component_05"],
        "component_05_source": context["components"]["entry"],
        "component_05_binding_sha256": context["components"]["binding_sha256"],
        "minimum_components": lrs.MIN_COMPONENTS,
        "near_tie_margin_nats_per_snp": lrs.MARGIN,
        "margin_rule": "strict top-second gap > 0.001; equality is near_tie",
        "sg_independent": True,
        "cross_sg_consensus_required": False,
        "leave_one_component_reported_but_not_gated": True,
        "stage_references": list(stage_refs),
        "cell_count": 300,
        "window_count": 15,
        "sg_windows": {sg: list(_sg_windows(sg)) for sg in SG_NAMES},
        "outputs": {
            "scores": {sg: f"{sg}.json" for sg in SG_NAMES},
            "summary": "summary.json",
        },
        "policy": {
            "requires_complete_300_real_outputs": True,
            "fresh_score_root_required": True,
            "auto_expansion": False,
            "automatic_fine_grid": False,
            "automatic_c_calibration": False,
            "retain_all_scores": True,
        },
        "limits": "Per-subgenome LR24 OOB scoring only; no fine grid, c calibration, "
                  "CL/joint, k/c, FS non-CP, chr6/chr7, or protected sample use.",
    }


def _write_score_bundle(
    root: Path,
    context: Mapping[str, Any],
    stage_refs: Sequence[Mapping[str, Any]],
    evaluation: Mapping[str, Any],
) -> dict[str, Any]:
    if evaluation.get("format") != EVALUATION_FORMAT:
        raise Refusal("Frozen evaluation format differs")
    plan = _score_plan(context, stage_refs)
    _check_space(root)
    _create_fresh_stage_root(root)
    plan_path = root / "plan.json"
    _write_json_exclusive(plan_path, plan)
    score_files: dict[str, dict[str, Any]] = {}
    for sg in SG_NAMES:
        payload = {
            "format": SCORE_FORMAT,
            "analysis_step": "R94b",
            "sg": sg,
            "scoring_engine": evaluation["scoring_engine"],
            "component_05_source": context["components"]["entry"],
            "component_05_binding_sha256": context["components"]["binding_sha256"],
            "score": evaluation["sg_results"][sg],
        }
        path = root / f"{sg}.json"
        _write_json_exclusive(path, payload)
        score_files[sg] = {
            "path": str(path),
            "sha256": si.sha256_file(path),
        }
    summary = {
        "format": SCORE_FORMAT,
        "analysis_step": "R94b",
        "status": "PASSED",
        "score_root": str(root),
        "plan_sha256": si.sha256_file(plan_path),
        "fingerprint": context["fingerprint"],
        "script": context["runner"],
        "plan_file": context["plan_file"],
        "input": plan["input"],
        "scoring_engine": plan["scoring_engine"],
        "component_05": plan["component_05"],
        "component_05_source": plan["component_05_source"],
        "component_05_binding_sha256": plan["component_05_binding_sha256"],
        "component_05_count": context["components"]["count"],
        "component_05_distinct_count": context["components"]["distinct_count"],
        "near_tie_margin_nats_per_snp": plan["near_tie_margin_nats_per_snp"],
        "margin_rule": plan["margin_rule"],
        "sg_independent": True,
        "cross_sg_consensus_required": False,
        "no_shared_parameter_required_across_sg": True,
        "accepted_by_sg": evaluation["accepted_by_sg"],
        "winners_by_sg": evaluation["winners_by_sg"],
        "any_sg_accepted": evaluation["any_sg_accepted"],
        "sg_files": score_files,
        "stage_references": plan["stage_references"],
        "complete_300_cells": True,
        "automatic_next_step": None,
        "fine_grid_started": False,
        "c_calibration_started": False,
        "limits": evaluation["limits"],
    }
    _write_json_exclusive(root / "summary.json", summary)
    return summary


def _run_score(context: Mapping[str, Any] | None = None) -> dict[str, Any]:
    """Read the complete 300 real outputs and write per-SG authoritative scores."""
    if context is None:
        context = _load_context(include_legacy=False)
    _validate_fresh_stage_root(SCORE_ROOT, RUN_DIR, SCORE_ROOT.name)
    _pilot_clearance(context)
    observations, stage_refs = _collect_score_observations(context)
    evaluation = evaluate_frozen_selection(
        observations, context["components"]["component_05"]
    )
    return _write_score_bundle(SCORE_ROOT, context, stage_refs, evaluation)

def _run_cell(
    record: Mapping[str, Any],
    *,
    expected_cp_sha: str | None = None,
    expected_time_sha: str | None = None,
    expected_runner_sha: str | None = None,
    timeout_seconds: float | None = None,
    preexec: Callable[[], None] | None = None,
    storage_check: Callable[[Path, int], Mapping[str, Any]] | None = None,
) -> dict[str, Any]:
    if timeout_seconds is None:
        timeout_seconds = STAGE_CP_LIMIT_SECONDS
    timeout = float(timeout_seconds)
    if not math.isfinite(timeout) or timeout <= 0.0:
        raise Refusal(f"Invalid R94 CP timeout: {timeout_seconds!r}")
    cp_path = Path(record["argv"][0])
    cp_sha = expected_cp_sha or record["cp_binary_sha256"]
    time_path = Path(record["time_binary_path"])
    time_sha = expected_time_sha or record["time_binary_sha256"]
    runner_sha = expected_runner_sha or record.get("runner_sha256")
    sp._source_entry(cp_path, cp_sha, "cp_binary")
    sp._source_entry(time_path, time_sha, "time_wrapper", allow_root=True)
    if runner_sha is not None:
        sp._source_entry(SCRIPT, runner_sha, "R94 runner")
    _verify_input_files(record)
    stage_root = Path(record["stage_root"])
    if storage_check is None:
        storage_check = _check_space
    storage_check(stage_root, STAGE_RESERVE_BYTES)
    cell_dir = Path(record["cell_dir"])
    if cell_dir.parent != stage_root / "cells":
        raise Refusal("Cell directory location differs")
    if cell_dir.exists() or cell_dir.is_symlink():
        raise FileExistsError(f"Fresh cell directory required: {cell_dir}")
    status_path = Path(record["status_path"])
    stdout_path = Path(record["stdout_path"])
    if status_path.exists() or status_path.is_symlink():
        raise FileExistsError(f"Fresh cell status required: {status_path}")
    if stdout_path.exists() or stdout_path.is_symlink():
        raise FileExistsError(f"Fresh cell stdout required: {stdout_path}")
    _create_fresh_cell_dir(cell_dir)
    env = os.environ.copy()
    env.update(official.THREAD_ENV)
    env["PYTHONDONTWRITEBYTECODE"] = "1"
    selected_cpu = None
    available = sorted(os.sched_getaffinity(0))
    if available:
        selected_cpu = available[0]
    proc: subprocess.Popen[bytes] | None = None
    stdout_fd: int | None = None
    failure: BaseException | None = None
    timed_out = False
    stop_reason: str | None = None
    child_cwd: str | None = None
    started = time.monotonic()
    deadline = started + timeout
    cp_invoked = False
    parsed: dict[str, Any] | None = None
    try:
        stdout_fd = os.open(
            stdout_path,
            os.O_WRONLY | os.O_CREAT | os.O_EXCL | os.O_NOFOLLOW,
            0o600,
        )
        with os.fdopen(stdout_fd, "wb") as handle:
            stdout_fd = None
            proc = subprocess.Popen(
                [str(time_path), "-v", *record["argv"]],
                stdout=handle,
                stderr=subprocess.STDOUT,
                cwd=record["run_cwd"],
                env=env,
                preexec_fn=preexec or sp._single_core_limit,
                start_new_session=True,
            )
            cp_invoked = True
            for _ in range(50):
                try:
                    child_cwd = os.readlink(f"/proc/{proc.pid}/cwd")
                    break
                except FileNotFoundError:
                    if proc.poll() is not None:
                        break
                    time.sleep(0.01)
            if child_cwd is not None and Path(child_cwd) != Path(record["run_cwd"]).resolve():
                raise Refusal("CP child cwd differs from the planned cwd")
            while True:
                try:
                    proc.wait(timeout=0.5)
                except subprocess.TimeoutExpired:
                    pass
                if proc.returncode is not None:
                    break
                if time.monotonic() >= deadline:
                    timed_out = True
                    stop_reason = f"job timeout after {timeout:g}s"
                    official._stop_process_group(proc)
                    break
                try:
                    storage_check(stage_root, 0)
                except OSError as exc:
                    stop_reason = str(exc)
                    official._stop_process_group(proc)
                    break
        if proc.returncode != 0 or stop_reason:
            raise Refusal(stop_reason or f"Official CP exited with status {proc.returncode}")
        parsed = _validate_cell_outputs(record)
    except BaseException as exc:
        failure = exc
        if proc is not None and proc.poll() is None:
            official._stop_process_group(proc)
    finally:
        if stdout_fd is not None:
            os.close(stdout_fd)
    resources = None
    stdout_sha = None
    output_files = []
    scan_error = None
    if stdout_path.exists() and stdout_path.is_file():
        try:
            stdout_entry = sp._source_entry(stdout_path, None, "cell stdout")
            stdout_sha = stdout_entry["sha256"]
            try:
                resources = sp._parse_resources(stdout_path.read_text())
            except Exception as exc:
                scan_error = str(exc)
        except Exception as exc:
            scan_error = str(exc)
    try:
        output_files = _scan_cell_files(cell_dir, exclude_status=True)
    except Exception as exc:
        scan_error = scan_error or str(exc)
    row: dict[str, Any] = {
        "format": CELL_FORMAT,
        "stage": record["stage"],
        "cell_id": record["cell_id"],
        "window": record["window"],
        "subgenome": record["subgenome"],
        "Ne": record["Ne"],
        "mu": record["mu"],
        "argv": record["argv"],
        "argv_sha256": record["argv_sha256"],
        "cell_dir": record["cell_dir"],
        "stdout_path": record["stdout_path"],
        "status_path": record["status_path"],
        "cp_binary_path": str(cp_path),
        "cp_binary_sha256": cp_sha,
        "time_binary_path": str(time_path),
        "time_binary_sha256": time_sha,
        "runner_sha256": runner_sha,
        "cp_invoked": cp_invoked,
        "exit": proc.returncode if proc is not None else None,
        "timed_out": timed_out,
        "stop_reason": stop_reason,
        "timeout_seconds": timeout,
        "child_cwd": child_cwd,
        "single_core": True,
        "selected_cpu": selected_cpu,
        "address_space_bytes": STAGE_CP_ADDRESS_SPACE_BYTES,
        "thread_env": dict(official.THREAD_ENV),
        "elapsed_seconds": time.monotonic() - started,
        "stdout_sha256": stdout_sha,
        "output_files": output_files,
        "output_disk_bytes": sum(entry["bytes"] for entry in output_files),
        "disk_free_bytes_after": shutil.disk_usage(cell_dir).free,
        "finished_utc": _utc(),
        "validated": failure is None and parsed is not None,
        "status": "VALIDATED" if failure is None and parsed is not None else "FAILED",
    }
    if resources is not None:
        row["resources"] = resources
    if scan_error is not None:
        row["scan_error"] = scan_error
    if parsed is not None:
        row.update({
            "stdout_parse": parsed["stdout"],
            "empar_log_likelihood": parsed["empar"],
            "empar_raw": parsed["empar_raw"],
            "chunkcounts": parsed["chunkcounts"],
        })
    if failure is not None:
        row["error"] = str(failure)
    _write_json_exclusive(status_path, row)
    if failure is not None:
        raise failure
    if parsed is None:
        raise Refusal(f"Cell did not produce validated outputs: {record['cell_id']}")
    return row


def _pilot_verification(
    root: Path, context: Mapping[str, Any]
) -> dict[str, Any]:
    plan = _read_json_file(root / "plan.json", "pilot plan")
    errors: list[dict[str, Any]] = []
    if plan.get("format") != STAGE_FORMAT or plan.get("stage") != "pilot":
        raise Refusal("Pilot plan stage differs")
    if plan.get("fingerprint") != context["fingerprint"]:
        errors.append({"kind": "pilot_plan_fingerprint"})
    if plan.get("cell_count") != 12 or len(plan.get("cells", [])) != 12:
        raise Refusal("Pilot plan does not contain exactly 12 cells")
    old = context.get("legacy_reference")
    if not isinstance(old, Mapping) or old.get("all_pass") is not True:
        errors.append({"kind": "legacy_forward_baseline"})
    old_by_cell = old.get("official_by_cell", {}) if isinstance(old, Mapping) else {}
    if isinstance(old, Mapping) and old.get("recipient") != OLD_RECIPIENT:
        errors.append({"kind": "legacy_recipient"})
    expected_cell_ids = {_cell_id(window, ne, mu) for window, ne, mu in _pilot_cell_pairs(context["freeze"])}
    actual_cell_ids = {cell["cell_id"] for cell in plan.get("cells", [])}
    if actual_cell_ids != expected_cell_ids:
        errors.append({"kind": "pilot_cell_set"})
    max_new_forward = 0.0
    max_new_forward_per_call = 0.0
    max_new_old = 0.0
    max_new_old_per_call = 0.0
    compared_recipients = 0
    compared_new_old = 0
    cell_reports = []
    for cell in plan["cells"]:
        cell_id = cell["cell_id"]
        report: dict[str, Any] = {"cell_id": cell_id}
        try:
            _verify_cell_evidence(cell)
            outputs = _load_new_outputs(cell)
        except Exception as exc:
            errors.append({"kind": "pilot_cell_evidence", "cell_id": cell_id,
                           "error": str(exc)})
            report["error"] = str(exc)
            cell_reports.append(report)
            continue
        window = context["panel"]["windows"][cell["window"]]
        for index, recipient in enumerate(EXPECTED_DONORS):
            forward, called = _forward_for_recipient(
                window, index, cell["Ne"], cell["mu"]
            )
            official_value = outputs["empar"][recipient]
            difference = abs(forward - official_value)
            per_call = difference / called
            max_new_forward = max(max_new_forward, difference)
            max_new_forward_per_call = max(max_new_forward_per_call, per_call)
            compared_recipients += 1
            if not (difference <= FORWARD_ABS_TOL and per_call <= FORWARD_CALL_TOL):
                errors.append({
                    "kind": "new_forward",
                    "cell_id": cell_id,
                    "recipient": recipient,
                    "abs_difference": difference,
                    "per_call_difference": per_call,
                })
        if old_by_cell:
            try:
                old_value = float(old_by_cell[cell_id])
                new_value = outputs["empar"][OLD_RECIPIENT]
                difference = abs(new_value - old_value)
                per_call = difference / cell["marker_count"]
                max_new_old = max(max_new_old, difference)
                max_new_old_per_call = max(max_new_old_per_call, per_call)
                compared_new_old += 1
                if not (difference <= FORWARD_ABS_TOL and per_call <= FORWARD_CALL_TOL):
                    errors.append({
                        "kind": "new_vs_legacy",
                        "cell_id": cell_id,
                        "abs_difference": difference,
                        "per_call_difference": per_call,
                    })
            except Exception as exc:
                errors.append({"kind": "new_vs_legacy", "cell_id": cell_id,
                               "error": str(exc)})
        report.update({
            "marker_count": cell["marker_count"],
            "independent_forward_recipients": 24,
            "legacy_new_vs_old_checked": True,
            "validated": True,
        })
        cell_reports.append(report)
    if compared_recipients != 288:
        errors.append({"kind": "new_forward_count", "compared": compared_recipients})
    if compared_new_old != 12 and old_by_cell:
        errors.append({"kind": "new_vs_legacy_count", "compared": compared_new_old})
    return {
        "format": VERIFICATION_FORMAT,
        "analysis_step": "R94b",
        "stage": "pilot",
        "root": str(root),
        "all_pass": not errors,
        "errors": errors,
        "cell_count": 12,
        "cell_ids": [cell["cell_id"] for cell in plan["cells"]],
        "comparison_counts": {
            "new_forward_recipient_cells": compared_recipients,
            "new_vs_legacy_cells": compared_new_old,
            "legacy_forward_cells": int(old.get("tasks", 0)) if isinstance(old, Mapping) else 0,
        },
        "max_abs_new_forward_difference": max_new_forward,
        "max_per_call_new_forward_difference": max_new_forward_per_call,
        "max_abs_new_vs_legacy_difference": max_new_old,
        "max_per_call_new_vs_legacy_difference": max_new_old_per_call,
        "tolerances": {
            "abs_log_likelihood": FORWARD_ABS_TOL,
            "per_observed_call": FORWARD_CALL_TOL,
        },
        "legacy_reference": {
            "all_pass": bool(old.get("all_pass")) if isinstance(old, Mapping) else False,
            "recipient": OLD_RECIPIENT,
            "max_abs_difference": old.get("max_abs_difference") if isinstance(old, Mapping) else None,
        },
        "cell_reports": cell_reports,
        "limits": "Independent normalized forward and legacy ABD_0339 single-person "
                  "corners are internal comparators; target contributes to MAC2. "
                  "No scoring or parameter selection is performed here.",
    }


def _require_legacy(context: Mapping[str, Any]) -> None:
    legacy = context.get("legacy_reference")
    if not isinstance(legacy, Mapping) or legacy.get("all_pass") is not True:
        raise Refusal("Legacy independent-forward control did not pass")


def _dry_run_payload(context: Mapping[str, Any]) -> dict[str, Any]:
    _require_legacy(context)
    _validate_fresh_stage_root(PILOT_ROOT, RUN_DIR, "oob_pilot_v1")
    _validate_fresh_stage_root(REMAINING_ROOT, RUN_DIR, "oob_remaining_v1")
    _validate_fresh_stage_root(SCORE_ROOT, RUN_DIR, SCORE_ROOT.name)
    pilot_plan = _stage_plan("pilot", PILOT_ROOT, context)
    remaining_plan = _stage_plan("remaining", REMAINING_ROOT, context)
    all_pairs = _all_cell_pairs(context["freeze"])
    pilot_pairs = _pilot_cell_pairs(context["freeze"])
    remaining_pairs = _remaining_cell_pairs(context["freeze"])
    if len(pilot_plan["cells"]) != 12 or len(remaining_plan["cells"]) != 288:
        raise Refusal("Dry-run stage cell counts differ")
    if set(pilot_pairs) & set(remaining_pairs):
        raise Refusal("Pilot and remaining cells overlap")
    if set(pilot_pairs) | set(remaining_pairs) != set(all_pairs):
        raise Refusal("Pilot and remaining cells do not partition the full grid")
    stages = [pilot_plan, remaining_plan]
    all_cell_ids = [cell["cell_id"] for stage in stages for cell in stage["cells"]]
    if len(all_cell_ids) != 300 or len(set(all_cell_ids)) != 300:
        raise Refusal("Dry-run 300-cell plan is not unique")
    pilot_space = _space_evidence(PILOT_ROOT)
    remaining_space = _space_evidence(REMAINING_ROOT)
    score_space = _space_evidence(SCORE_ROOT)
    data1 = Path("/data1")
    data1_free = shutil.disk_usage(data1).free if data1.is_dir() else None
    commands = _future_commands()
    payload = {
        "format": DRY_RUN_FORMAT,
        "analysis_step": "R94b",
        "status": "PASSED",
        "mode": "real dry-run; no CP/FS non-CP/k/c execution or scoring",
        "cp_invoked": False,
        "combine_invoked": False,
        "k_c_invoked": False,
        "protected_or_chr6_chr7_invoked": False,
        "scoring_performed": False,
        "scoring_evaluator_implemented": True,
        "stage_directories_created": False,
        "files_written": False,
        "script": context["runner"],
        "plan_file": context["plan_file"],
        "input": {
            "root": context["panel"]["root"],
            "manifest": context["panel"]["manifest_entry"],
            "summary_sha256": context["panel"]["summary_sha256"],
            "window_count": 15,
            "donor_count": 24,
        },
        "freeze": context["freeze_entry"],
        "sources": context["sources"],
        "fingerprint": context["fingerprint"],
        "grid": {
            "Ne": list(EXPECTED_NE),
            "mu": list(EXPECTED_MU),
            "windows": list(EXPECTED_WINDOWS),
            "coarse_cell_count": len(all_pairs),
            "pilot_cell_count": len(pilot_pairs),
            "remaining_cell_count": len(remaining_pairs),
            "all_cell_count": 300,
        },
        "stage_roots": {
            "pilot": str(PILOT_ROOT),
            "remaining": str(REMAINING_ROOT),
            "both_fresh_and_not_symlinks": True,
        },
        "score_root": {
            "root": str(SCORE_ROOT),
            "fresh_and_not_symlink": True,
            "plan_path": str(SCORE_ROOT / "plan.json"),
            "summary_path": str(SCORE_ROOT / "summary.json"),
            "per_sg_paths": {sg: str(SCORE_ROOT / f"{sg}.json") for sg in SG_NAMES},
        },
        "scoring": {
            "engine": "lr24_oob_score.score_oob",
            "engine_path": str(SCORE_SCRIPT),
            "engine_sha256": SCORE_SHA,
            "adapter_function": "evaluate_frozen_selection",
            "adapter_is_thin": True,
            "secondary_embedded_algorithm": False,
            "sg_independent": True,
            "cross_sg_consensus_required": False,
            "no_shared_parameter_required_across_sg": True,
            "component_05_source": context["components"]["entry"],
            "component_05": context["components"]["component_05"],
            "component_05_count": context["components"]["count"],
            "component_05_distinct_count": context["components"]["distinct_count"],
            "component_05_binding_sha256": context["components"]["binding_sha256"],
            "minimum_components": lrs.MIN_COMPONENTS,
            "near_tie_margin_nats_per_snp": lrs.MARGIN,
            "margin_rule": "strict top-second gap > 0.001; equality is near_tie",
            "leave_one_window_required": f"{lrs.MIN_SAME_WINDOWS}/5",
            "leave_one_recipient_required": f"{lrs.MIN_SAME_RECIPIENTS}/{lrs.N_PEOPLE}",
            "leave_one_component_reported_but_not_gated": True,
            "reads_complete_300_real_outputs": True,
            "automatic_next_step": None,
            "fine_grid_started": False,
            "c_calibration_started": False,
        },
        "stage_plans": {
            "pilot": {
                "cell_count": pilot_plan["cell_count"],
                "cells_sha256": pilot_plan["cells_sha256"],
                "cell_ids": [cell["cell_id"] for cell in pilot_plan["cells"]],
                "root": str(PILOT_ROOT),
                "plan_path": str(PILOT_ROOT / "plan.json"),
            },
            "remaining": {
                "cell_count": remaining_plan["cell_count"],
                "cells_sha256": remaining_plan["cells_sha256"],
                "first_cell_ids": [cell["cell_id"] for cell in remaining_plan["cells"][:5]],
                "last_cell_ids": [cell["cell_id"] for cell in remaining_plan["cells"][-5:]],
                "root": str(REMAINING_ROOT),
                "plan_path": str(REMAINING_ROOT / "plan.json"),
            },
        },
        "legacy_forward_control": context["legacy_reference"],
        "resources": {
            "single_core": True,
            "address_space_bytes": STAGE_CP_ADDRESS_SPACE_BYTES,
            "timeout_seconds": STAGE_CP_LIMIT_SECONDS,
            "pilot": {
                "cell_count": 12,
                "address_space_bytes": STAGE_CP_ADDRESS_SPACE_BYTES,
                "timeout_seconds": STAGE_CP_LIMIT_SECONDS,
            },
            "remaining": {
                "cell_count": 288,
                "address_space_bytes": STAGE_CP_ADDRESS_SPACE_BYTES,
                "timeout_seconds": STAGE_CP_LIMIT_SECONDS,
            },
        },
        "space": {
            "pilot": pilot_space,
            "remaining": remaining_space,
            "score": score_space,
            "data1_free_bytes": data1_free,
        },
        "commands": commands,
        "checks": {
            "r92_manifest_and_15_summaries": True,
            "r92_60_input_files": True,
            "scripts_and_binaries": True,
            "legacy_forward_control": True,
            "pilot_remaining_partition": True,
            "stage_roots_fresh": True,
            "score_root_fresh": True,
            "authoritative_scoring_engine": True,
            "component_05_bound": True,
            "no_cross_sg_consensus_required": True,
            "no_cp_invoked": True,
            "space_gate": True,
        },
        "limits": "R94b implements the command harness, explicit two-stage CP controller, "
                  "thin authoritative score_oob adapter, and standalone per-subgenome scoring "
                  "into a fresh root. No real CP, FS non-CP, k/c, scoring, selection, "
                  "fine grid, c calibration, deletion, commit, or delegation occurs in the "
                  "dry run. The pilot remains available only through an explicit run command; "
                  "the remaining 288 are never auto-expanded.",
    }
    return payload


def _future_commands() -> dict[str, str]:
    prefix = [
        "taskset",
        "-c",
        "0",
        "env",
        "PYTHONDONTWRITEBYTECODE=1",
        "OMP_NUM_THREADS=1",
        "OPENBLAS_NUM_THREADS=1",
        "MKL_NUM_THREADS=1",
        "NUMEXPR_NUM_THREADS=1",
        "NUMBA_NUM_THREADS=1",
        sys.executable,
        "-B",
        str(SCRIPT),
    ]
    test_prefix = prefix[:-1] + ["-m", "unittest", "-v", "test_lr24_oob_grid"]
    return {
        "plan": shlex.join(prefix + ["plan"]),
        "pilot": shlex.join(prefix + ["run", "--stage", "pilot", "--execute"]),
        "remaining": shlex.join(
            prefix + ["run", "--stage", "remaining", "--execute"]
        ),
        "verify_pilot": shlex.join(prefix + ["verify-pilot"]),
        "score": shlex.join(prefix + ["score"]),
        "tests": shlex.join(test_prefix),
    }


def _stage_summary(
    stage: str,
    root: Path,
    plan: Mapping[str, Any],
    plan_path: Path,
    rows: Sequence[Mapping[str, Any]],
    *,
    status: str,
    error: str | None,
    verification: Mapping[str, Any] | None,
    pilot_reference: Mapping[str, Any] | None,
    failed_cell: str | None,
) -> dict[str, Any]:
    cells = [
        {
            "cell_id": row["cell_id"],
            "status": row["status"],
            "validated": row["validated"],
            "argv_sha256": row["argv_sha256"],
            "status_sha256": si.sha256_file(Path(row["status_path"])),
            "stdout_sha256": row.get("stdout_sha256"),
            "exit": row.get("exit"),
        }
        for row in rows
    ]
    resource_rows = [row["resources"] for row in rows if "resources" in row]
    verification_sha = None
    if verification is not None:
        verification_sha = si.sha256_file(root / "verification.json")
    return {
        "format": STAGE_FORMAT,
        "analysis_step": "R94b",
        "stage": stage,
        "status": status,
        "error": error,
        "failed_cell": failed_cell,
        "stage_root": str(root),
        "plan_sha256": si.sha256_file(plan_path),
        "fingerprint": plan["fingerprint"],
        "script": plan["script"],
        "input": plan["input"],
        "cells_sha256": plan["cells_sha256"],
        "cell_count": len(plan["cells"]),
        "planned_cells": plan["cell_count"],
        "completed_cells": len(rows),
        "validated_cells": sum(1 for row in rows if row.get("validated") is True),
        "cp_invoked": any(row.get("cp_invoked") for row in rows),
        "combine_invoked": False,
        "k_c_invoked": False,
        "auto_expansion": False,
        "cells": cells,
        "resources": {
            "sum_user_seconds": sum(row["user_seconds"] for row in resource_rows),
            "sum_system_seconds": sum(row["system_seconds"] for row in resource_rows),
            "sum_cpu_seconds": sum(row["cpu_seconds"] for row in resource_rows),
            "sum_elapsed_seconds": sum(row["elapsed_seconds"] for row in resource_rows),
            "max_rss_kbytes": max(
                (row["max_rss_kbytes"] for row in resource_rows), default=0
            ),
            "max_percent_cpu": max(
                (row["percent_cpu"] for row in resource_rows), default=0
            ),
            "timeout_seconds": STAGE_CP_LIMIT_SECONDS,
            "single_core": True,
            "address_space_bytes": STAGE_CP_ADDRESS_SPACE_BYTES,
        },
        "disk_free_bytes_after": shutil.disk_usage(root).free,
        "verification_sha256": verification_sha,
        "verification": verification,
        "pilot_reuse": pilot_reference,
        "limits": "R94 command execution/validation only; no scoring, selection, "
                  "CL/joint, k/c, FS non-CP, chr6/chr7, or protected sample use.",
    }


def _run_stage(stage: str, *, execute: bool) -> dict[str, Any]:
    if stage not in STAGE_ORDER:
        raise Refusal(f"Unknown stage: {stage}")
    if not execute:
        raise Refusal("Actual CP execution requires explicit --execute")
    root = STAGE_ROOT[stage]
    _validate_fresh_stage_root(root, RUN_DIR, root.name)
    context = _load_context(include_legacy=True)
    _require_legacy(context)
    pilot_reference = None
    if stage == "remaining":
        pilot_reference = _pilot_clearance(context)
    plan = _stage_plan(stage, root, context, pilot_reference=pilot_reference)
    if len(plan["cells"]) != STAGE_COUNTS[stage]:
        raise Refusal("Stage plan cell count differs")
    _check_space(root)
    _create_fresh_stage_root(root)
    plan_path = root / "plan.json"
    _write_json_exclusive(plan_path, plan)
    rows: list[dict[str, Any]] = []
    current: Mapping[str, Any] | None = None
    failure: BaseException | None = None
    verification = None
    started_utc = _utc()
    try:
        for cell in plan["cells"]:
            current = cell
            rows.append(_run_cell(cell))
            current = None
            _check_space(root, reserve=0)
        final_context = _load_context(include_legacy=False)
        if final_context["fingerprint"] != plan["fingerprint"]:
            raise Refusal("R94 source/input fingerprint changed during the stage")
        if stage == "pilot":
            verification = _pilot_verification(root, context)
            _write_json_exclusive(root / "verification.json", verification)
            if verification.get("all_pass") is not True:
                raise Refusal("Pilot independent-forward/legacy verification failed")
        summary = _stage_summary(
            stage,
            root,
            plan,
            plan_path,
            rows,
            status="PASSED",
            error=None,
            verification=verification,
            pilot_reference=pilot_reference,
            failed_cell=None,
        )
        _write_json_exclusive(root / "summary.json", summary)
        return summary
    except BaseException as exc:
        failure = exc
        if current is not None and Path(current["status_path"]).exists():
            try:
                failed_row = _read_json_file(
                    Path(current["status_path"]), f"failed cell {current['cell_id']}"
                )
                if failed_row.get("validated") is False:
                    rows.append(failed_row)
            except Exception:
                pass
        if verification is None and (root / "verification.json").exists():
            try:
                verification = _read_json_file(
                    root / "verification.json", "pilot verification"
                )
            except Exception:
                verification = None
        summary = _stage_summary(
            stage,
            root,
            plan,
            plan_path,
            rows,
            status="FAILED",
            error=str(failure),
            verification=verification,
            pilot_reference=pilot_reference,
            failed_cell=current["cell_id"] if current is not None else None,
        )
        if not (root / "summary.json").exists():
            _write_json_exclusive(root / "summary.json", summary)
        raise


def _parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        description="R94b LR24 OOB all-versus-all grid harness and scoring adapter"
    )
    sub = parser.add_subparsers(dest="action", required=True)
    sub.add_parser("plan", help="real no-CP dry run over frozen R92 inputs")
    run = sub.add_parser("run", help="execute exactly one explicit stage")
    run.add_argument("--stage", choices=STAGE_ORDER, required=True)
    run.add_argument(
        "--execute",
        action="store_true",
        help="required explicit authorization to invoke the official CP binary",
    )
    sub.add_parser(
        "verify-pilot", help="independently verify pilot outputs and legacy corners"
    )
    sub.add_parser(
        "score",
        help="score the complete 300 real outputs per subgenome into a fresh root",
    )
    return parser


def main(argv: Sequence[str] | None = None) -> int:
    parser = _parser()
    args = parser.parse_args(argv)
    try:
        sp._single_core_limit()
        if args.action == "plan":
            context = _load_context(include_legacy=True)
            payload = _dry_run_payload(context)
            print(json.dumps(payload, indent=2, sort_keys=True, allow_nan=False))
            return 0
        if args.action == "run":
            if not args.execute:
                raise Refusal("run requires explicit --execute")
            summary = _run_stage(args.stage, execute=True)
            print(json.dumps(summary, indent=2, sort_keys=True, allow_nan=False))
            return 0
        if args.action == "verify-pilot":
            context = _load_context(include_legacy=True)
            result = _pilot_verification(PILOT_ROOT, context)
            print(json.dumps(result, indent=2, sort_keys=True, allow_nan=False))
            return 0 if result.get("all_pass") is True else 2
        if args.action == "score":
            context = _load_context(include_legacy=False)
            summary = _run_score(context)
            print(json.dumps(summary, indent=2, sort_keys=True, allow_nan=False))
            return 0
        raise Refusal(f"Unknown action: {args.action}")
    except Exception as exc:
        print(json.dumps({"status": "FAILED", "error": str(exc)}, sort_keys=True))
        return 2


if __name__ == "__main__":
    raise SystemExit(main())
