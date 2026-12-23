#!/usr/bin/env python3
"""Pre-registered MAC2/MAC1 IBD spike planning and guarded execution.

The frozen design is documented in
/data/home/tusr1/01projects/vmap4/22popstruct.genome/56run_wheat_cp_stability/IBD_SPIKE_PLAN.md
and uses the IBD85 24-donor roster / 12 disjoint source->recipient pairs, one
shared 4 cM target per chromosome, two marker bases, original and copied
panels, and the two official callers with defaults.

`dry` is read-only.  `run` creates the one permitted result directory and
executes all 24 caller invocations serially; it refuses to start without both
an absent result path and --approved-create-result-dir.  This module never
writes caller output during tests or `dry`.
"""

from __future__ import annotations

import argparse
import bisect
import csv
import gzip
import hashlib
import itertools
import json
import math
import os
import re
import resource
import signal
import subprocess
import sys
import time
from dataclasses import dataclass, replace
from pathlib import Path
from typing import Callable, Dict, Iterable, Iterator, Mapping, Sequence, Tuple

ROOT = Path("/data/home/tusr1/01projects/vmap4/22popstruct.genome")
RUN_ROOT = ROOT / "56run_wheat_cp_stability"
OOB_ROOT = RUN_ROOT / "oob_inputs_v1"
OOB_MANIFEST = OOB_ROOT / "manifest.json"
RESULT_ROOT = RUN_ROOT / "ibd_spike_v1"
IBD85_PLAN = ROOT / "52run_finescale_ibd_multiregion/ibd/chr1A_controls_plan.json"
MAP_ROOT = ROOT / "51run_finescale_ibd_multichrom/maps"
IBD52 = ROOT / "52run_finescale_ibd_multiregion/ibd"
IBD44 = ROOT / "44run_finescale_ibd_pilot"
IBDSEQ_JAR = IBD44 / "official_sources/ibdseq.r1206.jar"
HAP_IBD_JAR = IBD44 / "hap_ibd_official_a3fdd2d/hap-ibd.jar"
JAVA = Path("/data/home/tusr1/miniconda3/envs/popstruct/bin/java")
TIME_BIN = Path("/usr/bin/time")
IBDSEQ_JAR_SHA256 = "6b750f46f5557e8c5e2f612449d34510c14392d427632ee850de5e96e5d0c2e1"
HAP_IBD_JAR_SHA256 = "88a9565c0499d9f6840d6cdef56fe2b052cc4ac0ebaaacfe52d7a9a5e2f2d9a0"
OOB_MANIFEST_SHA256 = "4cc364fb1d23cf68bd5711c292835721787393a23c7f394e9178988efafb22d5"
IBD85_PLAN_SHA256 = "9ab9b34a47b280af84169b7b9fe1cbd581858ca1e1d59871056611b226102de0"

CHROMS = ("chr1A", "chr1B", "chr1D")
MARKER_BASES = ("r92_mac2", "original_mac1")
PANELS = ("original", "positive")
CALLERS = ("hap_ibd", "ibdseq")
CALLER_OUTPUT_SUFFIX = {"hap_ibd": ".ibd.gz", "ibdseq": ".ibd"}
CALLER_HBD_SUFFIX = {"hap_ibd": ".hbd.gz", "ibdseq": ".hbd"}
TARGET_CM = 4.0
MIN_POWER_MARKERS = 100
THREADS = 2
MAX_RSS_KB = 8 * 1024 * 1024
MAX_ADDRESS_SPACE_BYTES = 8 * 1024 ** 3
CALL_TIMEOUT_SECONDS = 900
CALL_KILL_GRACE_SECONDS = 10
XMX = "-Xmx4g"
HAP_CM_TOLERANCE = 0.0011
EPS = 1e-12
# Verified from official IBDseq r1206 source:
# IbdSeqMain.printR2Exclusions writes markers whose isCorrelated bit is set
# (VcfMarkerData.checkLastMarkerR2 sets that "isExcluded" bit); midJobSummary
# reports nMarkers - nCorrelatedMarkers as LD-thinned, i.e. retained markers.
IBDSEQ_R2_FILTERED_ROLE = "excluded_correlated_markers"
IBDSEQ_LD_THINNED_ROLE = "retained_markers_after_LD_thinning"
IBDSEQ_MIN_ALLELES_ROLE = "excluded_below_minalleles"
JVM_RESOURCE_FLAGS = (
    XMX,
    "-XX:ActiveProcessorCount=2",
    "-XX:CompressedClassSpaceSize=128m",
    "-XX:ReservedCodeCacheSize=128m",
)
RESOURCE_LIMITS = {
    "threads": THREADS,
    "call_timeout_seconds": CALL_TIMEOUT_SECONDS,
    "kill_grace_seconds": CALL_KILL_GRACE_SECONDS,
    "max_address_space_bytes": MAX_ADDRESS_SPACE_BYTES,
    "max_rss_kb": MAX_RSS_KB,
    "jvm_flags": list(JVM_RESOURCE_FLAGS),
    "timeout_scope": "caller and descendants in the child process group",
}
IBDSEQ_LD_SEMANTICS = {
    "r2_filtered_file": IBDSEQ_R2_FILTERED_ROLE,
    "ld_thinned_log": IBDSEQ_LD_THINNED_ROLE,
    "minalleles_filter_role": IBDSEQ_MIN_ALLELES_ROLE,
    "minalleles_default": 2,
    "minalleles_log_pass_field": ">= minalleles",
    "minalleles_count_basis": "minor allele chromosome copies; a 1/1 donor contributes two, per r1206 MarkerData allele counts",
    "manual_sections": "IBDseq 07Nov13 manual sections 3.1 and 3.2",
    "basis": "IBDseq r1206 manual 3.1/3.2, IbdSeqMain.printR2Exclusions / midJobSummary and VcfMarkerData.readData/checkLastMarkerR2",
}

# Frozen by IBD85 (chr1A) and the same 4 cM endpoint rule on the same 51run maps.
TARGET_BP = {
    "chr1A": (566379818, 571282665),
    "chr1B": (673876353, 678255166),
    "chr1D": (436022705, 442105638),
}
TARGET_EXPECTED_SPAN_CM = {
    "chr1A": 4.00051697,
    "chr1B": 3.999946381,
    "chr1D": 4.0016884766,
}
MAP_EXPECTED_SHA256 = {
    "chr1A": "d3a0034d8fffed017754b6bf816e4963af0a61857da95763e1d747ee047f1bde",
    "chr1B": "6cfb29b6a74c759953fa280e7186018a28d8af461ae3f6530415d46d4f6074c6",
    "chr1D": "b2e4859eb7daf91b6e3bc87eea46a60ec7c4f89cae96311520fd0ce4a40ba54e",
}
MAC1_VCF_EXPECTED_SHA256 = {
    "chr1A": "0978cb907a02edef7b9e42da69ac9e4808731aa7b163bd891596b1bfd09da8df",
    "chr1B": "2d4d540ec13b43e916d276144e80ba718795a317506df423b126c0064c7454c8",
    "chr1D": "e665811a91a8a4fad700afa049fcb6ea8109b4345389fe91f0da8919ff6297be",
}
EXPECTED_MARKERS = {
    ("chr1A", "r92_mac2"): 7276,
    ("chr1B", "r92_mac2"): 5051,
    ("chr1D", "r92_mac2"): 869,
    ("chr1A", "original_mac1"): 12843,
    ("chr1B", "original_mac1"): 7355,
    ("chr1D", "original_mac1"): 2527,
}
EXPECTED_TARGET_MARKERS = {
    ("chr1A", "r92_mac2"): 2497,
    ("chr1B", "r92_mac2"): 1482,
    ("chr1D", "r92_mac2"): 232,
    ("chr1A", "original_mac1"): 3449,
    ("chr1B", "original_mac1"): 2261,
    ("chr1D", "original_mac1"): 1210,
}
EXPECTED_POLYMORPHIC = {
    ("chr1A", "r92_mac2", "original"): 7276,
    ("chr1B", "r92_mac2", "original"): 5051,
    ("chr1D", "r92_mac2", "original"): 869,
    ("chr1A", "r92_mac2", "positive"): 7102,
    ("chr1B", "r92_mac2", "positive"): 5012,
    ("chr1D", "r92_mac2", "positive"): 850,
    ("chr1A", "original_mac1", "original"): 12843,
    ("chr1B", "original_mac1", "original"): 7355,
    ("chr1D", "original_mac1", "original"): 2527,
    ("chr1A", "original_mac1", "positive"): 12479,
    ("chr1B", "original_mac1", "positive"): 6889,
    ("chr1D", "original_mac1", "positive"): 1955,
}
EXPECTED_TARGET_POLYMORPHIC = {
    ("chr1A", "r92_mac2", "original"): 2497,
    ("chr1B", "r92_mac2", "original"): 1482,
    ("chr1D", "r92_mac2", "original"): 232,
    ("chr1A", "r92_mac2", "positive"): 2323,
    ("chr1B", "r92_mac2", "positive"): 1443,
    ("chr1D", "r92_mac2", "positive"): 213,
    ("chr1A", "original_mac1", "original"): 3449,
    ("chr1B", "original_mac1", "original"): 2261,
    ("chr1D", "original_mac1", "original"): 1210,
    ("chr1A", "original_mac1", "positive"): 3085,
    ("chr1B", "original_mac1", "positive"): 1795,
    ("chr1D", "original_mac1", "positive"): 638,
}


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            h.update(chunk)
    return h.hexdigest()


def verify_sha256(path: Path, expected: str, label: str) -> str:
    if not path.is_file():
        raise FileNotFoundError(f"Missing {label}: {path}")
    got = sha256_file(path)
    if got != expected:
        raise ValueError(f"SHA-256 mismatch for {label}: {got} != {expected}")
    return got


def _check_marker_order(markers: Sequence["Marker"], label: str) -> None:
    positions = [m.pos for m in markers]
    if any(a >= b for a, b in zip(positions, positions[1:])):
        raise ValueError(f"Marker positions not strictly increasing: {label}")
    if len({(m.ident, m.pos) for m in markers}) != len(markers):
        raise ValueError(f"Duplicate marker identity: {label}")


def _validate_sequences(sequences: Sequence[str], n_sites: int, label: str) -> None:
    if len(sequences) == 0:
        raise ValueError(f"No sequences: {label}")
    for seq in sequences:
        if len(seq) != n_sites or set(seq) - {"0", "1"}:
            raise ValueError(f"Non-binary or wrong-length sequence: {label}")


@dataclass(frozen=True)
class Marker:
    chrom: str
    pos: int
    ident: str
    ref: str
    alt: str


@dataclass(frozen=True)
class Pair:
    area: str
    source: str
    recipient: str

    @property
    def key(self) -> Tuple[str, str]:
        return tuple(sorted((self.source, self.recipient)))


@dataclass(frozen=True)
class BaseData:
    chrom: str
    label: str
    markers: Tuple[Marker, ...]
    donor_ids: Tuple[str, ...]
    sequences: Tuple[str, ...]


@dataclass(frozen=True)
class GeneticMap:
    chrom: str
    rows: Tuple[Tuple[int, float], ...]

    def cm_at(self, pos: int) -> float:
        bps = [x[0] for x in self.rows]
        i = bisect.bisect_left(bps, pos)
        if i < len(self.rows) and self.rows[i][0] == pos:
            return self.rows[i][1]
        if i == 0 or i == len(self.rows):
            raise ValueError(f"Position {pos} outside map for {self.chrom}")
        lo_bp, lo_cm = self.rows[i - 1]
        hi_bp, hi_cm = self.rows[i]
        return lo_cm + (hi_cm - lo_cm) * (pos - lo_bp) / (hi_bp - lo_bp)


@dataclass(frozen=True)
class Target:
    chrom: str
    start_bp: int
    end_bp: int
    start_cm: float
    end_cm: float

    @property
    def span_cm(self) -> float:
        return self.end_cm - self.start_cm


@dataclass(frozen=True)
class PanelState:
    chrom: str
    marker_base: str
    panel: str
    sequences: Tuple[str, ...]
    input_sites: int
    target_sites: int
    poly_positions: Tuple[int, ...]
    target_poly_positions: Tuple[int, ...]


@dataclass(frozen=True)
class Inputs:
    pairs: Tuple[Pair, ...]
    donor_ids: Tuple[str, ...]
    maps: Mapping[str, GeneticMap]
    targets: Mapping[str, Target]
    bases: Mapping[Tuple[str, str], BaseData]
    panels: Mapping[Tuple[str, str, str], PanelState]
    changed_sites: Mapping[Tuple[str, str, Tuple[str, str]], int]
    source_hashes: Mapping[str, str]


@dataclass(frozen=True)
class RunSpec:
    run_id: str
    chrom: str
    marker_base: str
    panel: str
    caller: str
    input_vcf: Path
    map_path: Path
    out_prefix: Path
    expected_outputs: Tuple[Path, ...]
    command: Tuple[str, ...]
    command_sha256: str


@dataclass(frozen=True)
class CallSet:
    intervals: Mapping[Tuple[str, str], Tuple[Tuple[float, float], ...]]
    raw_lines: int
    self_removed: int
    folded_duplicate_rows: int
    distinct_pair_segments: int
    hbd_lines_excluded: int


# ---------------------------------------------------------------------------
# Input loading and contract checks


def read_oob(chrom: str, expected_ids: Sequence[str] | None = None) -> BaseData:
    d = OOB_ROOT / chrom
    id_rows = (d / "donors.ids").read_text().splitlines()
    if len(id_rows) != 24:
        raise ValueError(f"{chrom}: donors.ids must have 24 rows")
    ids = []
    for line in id_rows:
        fields = line.split("\t")
        if len(fields) != 3 or fields[0] != fields[1] or fields[2] != "1":
            raise ValueError(f"{chrom}: malformed donors.ids row: {line!r}")
        ids.append(fields[0])
    if len(set(ids)) != 24:
        raise ValueError(f"{chrom}: duplicate donor ID")
    if expected_ids is not None and tuple(ids) != tuple(expected_ids):
        raise ValueError(f"{chrom}: donor order differs from chr1A/OOB")

    marker_lines = (d / "markers.tsv").read_text().splitlines()
    if not marker_lines or marker_lines[0].split("\t") != ["chrom", "pos", "id", "ref", "alt"]:
        raise ValueError(f"{chrom}: unexpected markers.tsv header")
    markers = []
    for line in marker_lines[1:]:
        c, p, ident, ref, alt = line.split("\t")
        if c != chrom:
            raise ValueError(f"{chrom}: marker chromosome mismatch")
        markers.append(Marker(c, int(p), ident, ref, alt))
    _check_marker_order(markers, f"{chrom} OOB")

    phase = (d / "donors.phase").read_text().splitlines()
    if len(phase) != 3 + 24 or int(phase[0]) != 24 or int(phase[1]) != len(markers):
        raise ValueError(f"{chrom}: donors.phase header/count mismatch")
    header = phase[2].split()
    if not header or header[0] != "P":
        raise ValueError(f"{chrom}: donors.phase position row must start with P")
    positions = [int(x) for x in header[1:]]
    if positions != [m.pos for m in markers]:
        raise ValueError(f"{chrom}: donors.phase positions differ from markers.tsv")
    sequences = tuple(phase[3:])
    _validate_sequences(sequences, len(markers), f"{chrom} R92 MAC2")

    base = BaseData(chrom, "r92_mac2", tuple(markers), tuple(ids), sequences)
    if len(markers) != EXPECTED_MARKERS[(chrom, "r92_mac2")]:
        raise ValueError(f"{chrom}: unexpected R92 MAC2 marker count")
    return base


def read_mac1_vcf(chrom: str, wanted_ids: Sequence[str]) -> BaseData:
    path = IBD52 / f"{chrom}_official_v1/donor24.vcf.gz"
    verify_sha256(path, MAC1_VCF_EXPECTED_SHA256[chrom], f"{chrom} donor24 MAC1 VCF")
    markers = []
    sample_rows = []
    samples = None
    with gzip.open(path, "rt") as handle:
        for line in handle:
            if line.startswith("##"):
                continue
            if line.startswith("#CHROM\t"):
                if samples is not None:
                    raise ValueError(f"{chrom}: duplicate VCF header")
                cols = line.rstrip("\n").split("\t")
                samples = cols[9:]
                if len(samples) != 24 or len(set(samples)) != 24:
                    raise ValueError(f"{chrom}: VCF sample count/unique mismatch")
                if set(samples) != set(wanted_ids):
                    raise ValueError(f"{chrom}: VCF sample set differs from OOB")
                if cols[:9] != ["#CHROM", "POS", "ID", "REF", "ALT", "QUAL", "FILTER", "INFO", "FORMAT"]:
                    raise ValueError(f"{chrom}: unexpected VCF columns")
                continue
            if line.startswith("#"):
                continue
            if samples is None:
                raise ValueError(f"{chrom}: VCF record before header")
            r = line.rstrip("\n").split("\t")
            if len(r) != 9 + len(samples):
                raise ValueError(f"{chrom}: VCF row width mismatch")
            if r[8] != "GT":
                raise ValueError(f"{chrom}: expected GT-only VCF")
            markers.append(Marker(r[0], int(r[1]), r[2], r[3], r[4]))
            sample_rows.append(r[9:])
    if samples is None:
        raise ValueError(f"{chrom}: missing VCF header")
    if len(markers) != EXPECTED_MARKERS[(chrom, "original_mac1")]:
        raise ValueError(f"{chrom}: unexpected original MAC1 marker count")
    _check_marker_order(markers, f"{chrom} original MAC1")
    sample_index = {s: j for j, s in enumerate(samples)}
    ordered = []
    for sid in wanted_ids:
        col = sample_index[sid]
        bits = []
        for row in sample_rows:
            gt = row[col]
            if gt == "0/0":
                bits.append("0")
            elif gt == "1/1":
                bits.append("1")
            else:
                raise ValueError(f"{chrom}: non-homozygous/missing 24-marker genotype: {gt}")
        ordered.append("".join(bits))
    sequences = tuple(ordered)
    _validate_sequences(sequences, len(markers), f"{chrom} original MAC1")
    return BaseData(chrom, "original_mac1", tuple(markers), tuple(wanted_ids), sequences)


def read_pair_plan() -> Tuple[Pair, ...]:
    verify_sha256(IBD85_PLAN, IBD85_PLAN_SHA256, "IBD85 pair plan")
    obj = json.loads(IBD85_PLAN.read_text())
    raw_pairs = obj.get("pairs")
    if not isinstance(raw_pairs, list) or len(raw_pairs) != 12:
        raise ValueError("IBD85 pair plan must contain exactly 12 pairs")
    pairs = tuple(Pair(p["area"], p["copy_source"], p["copy_recipient"]) for p in raw_pairs)
    keys = [p.key for p in pairs]
    if len(set(keys)) != 12:
        raise ValueError("Duplicate unordered source/recipient pair")
    membership = [p.source for p in pairs] + [p.recipient for p in pairs]
    if any(a == b for a, b in ((p.source, p.recipient) for p in pairs)):
        raise ValueError("Self pair in fixed pair plan")
    if len(membership) != 24 or len(set(membership)) != 24:
        raise ValueError("Fixed pairs must consume each of 24 donors exactly once")
    a4 = [i for i in obj.get("intervals", []) if float(i.get("target_cm", -1)) == 4.0]
    if len(a4) != 1 or (int(a4[0]["start_bp"]), int(a4[0]["end_bp"])) != TARGET_BP["chr1A"]:
        raise ValueError("chr1A 4 cM interval differs from IBD85 plan")
    if abs(float(a4[0]["actual_cm"]) - TARGET_EXPECTED_SPAN_CM["chr1A"]) > 1e-9:
        raise ValueError("chr1A 4 cM actual span differs from IBD85 plan")
    return pairs


def read_map(chrom: str) -> GeneticMap:
    path = MAP_ROOT / f"{chrom}.map"
    verify_sha256(path, MAP_EXPECTED_SHA256[chrom], f"{chrom} 51run map")
    rows = []
    with path.open() as handle:
        for line in handle:
            if not line.strip() or line.startswith("#"):
                continue
            fields = line.split()
            if len(fields) != 4 or fields[0] != chrom:
                raise ValueError(f"{chrom}: malformed map row")
            rows.append((int(fields[3]), float(fields[2])))
    if len(rows) < 2 or any(a[0] >= b[0] for a, b in zip(rows, rows[1:])):
        raise ValueError(f"{chrom}: map positions not strictly increasing")
    if any(a[1] > b[1] for a, b in zip(rows, rows[1:])):
        raise ValueError(f"{chrom}: map cM not non-decreasing")
    return GeneticMap(chrom, tuple(rows))


def make_targets(maps: Mapping[str, GeneticMap]) -> Mapping[str, Target]:
    result = {}
    for chrom in CHROMS:
        start_bp, end_bp = TARGET_BP[chrom]
        gm = maps[chrom]
        start_cm, end_cm = gm.cm_at(start_bp), gm.cm_at(end_bp)
        span = end_cm - start_cm
        if abs(span - TARGET_EXPECTED_SPAN_CM[chrom]) > 1e-9:
            raise ValueError(f"{chrom}: 4 cM endpoint span changed: {span}")
        if not (gm.rows[0][0] <= start_bp < end_bp <= gm.rows[-1][0]):
            raise ValueError(f"{chrom}: target outside map")
        result[chrom] = Target(chrom, start_bp, end_bp, start_cm, end_cm)
    return result


def _check_pair_roster(pairs: Sequence[Pair], donor_ids: Sequence[str]) -> None:
    universe = set(donor_ids)
    seen = []
    for pair in pairs:
        if pair.source not in universe or pair.recipient not in universe:
            raise ValueError("Pair references an unknown donor")
        if pair.source == pair.recipient:
            raise ValueError("Self pair")
        seen.extend([pair.source, pair.recipient])
    if len(seen) != 24 or set(seen) != universe:
        raise ValueError("Pairs do not consume exactly the 24 donors")


def _check_mac2_subset(m2: BaseData, m1: BaseData) -> None:
    by_pos = {m.pos: (i, m) for i, m in enumerate(m1.markers)}
    mismatches = 0
    for m2_i, m2_marker in enumerate(m2.markers):
        if m2_marker.pos not in by_pos:
            raise ValueError(f"R92 MAC2 position {m2_marker.pos} absent from original MAC1")
        m1_i, m1_marker = by_pos[m2_marker.pos]
        if (m2_marker.ident, m2_marker.ref, m2_marker.alt) != (
            m1_marker.ident, m1_marker.ref, m1_marker.alt
        ):
            mismatches += 1
            continue
        for donor_i in range(24):
            if m2.sequences[donor_i][m2_i] != m1.sequences[donor_i][m1_i]:
                mismatches += 1
    if mismatches:
        raise ValueError(f"R92 MAC2/MAC1 allele or genotype mismatches: {mismatches}")


def _poly_positions(markers: Sequence[Marker], sequences: Sequence[str], start_bp: int | None = None, end_bp: int | None = None) -> Tuple[int, ...]:
    out = []
    for j, marker in enumerate(markers):
        if start_bp is not None and not (start_bp <= marker.pos <= end_bp):
            continue
        # Genotypes are homozygous 0/0 or 1/1 only, so one 1/1 donor is two
        # minor-allele copies (not one carrier); IBDseq default minalleles=2.
        if any(seq[j] == "1" for seq in sequences) and any(seq[j] == "0" for seq in sequences):
            out.append(marker.pos)
    return tuple(out)


def copy_sequences(base: BaseData, target: Target, pairs: Sequence[Pair]) -> Tuple[Tuple[str, ...], Dict[Tuple[str, str], int]]:
    donor_index = {sid: i for i, sid in enumerate(base.donor_ids)}
    original = base.sequences
    edited = list(original)
    within = [j for j, marker in enumerate(base.markers) if target.start_bp <= marker.pos <= target.end_bp]
    changed = {}
    for pair in pairs:
        if pair.source not in donor_index or pair.recipient not in donor_index:
            raise ValueError("Pair donor absent from base")
        si, ri = donor_index[pair.source], donor_index[pair.recipient]
        src = original[si]
        rec = original[ri]
        changed[pair.key] = sum(src[j] != rec[j] for j in within)
        new = list(edited[ri])
        for j in within:
            new[j] = src[j]
        edited[ri] = "".join(new)
    return tuple(edited), changed


def _make_panel_state(
    base: BaseData,
    panel: str,
    sequences: Sequence[str],
    target: Target,
) -> PanelState:
    if len(sequences) != 24:
        raise ValueError("Panel must contain 24 donors")
    poly = _poly_positions(base.markers, sequences)
    target_poly = tuple(
        pos for pos in poly if target.start_bp <= pos <= target.end_bp
    )
    input_sites = len(base.markers)
    target_sites = sum(target.start_bp <= m.pos <= target.end_bp for m in base.markers)
    if len(poly) != EXPECTED_POLYMORPHIC[(base.chrom, base.label, panel)]:
        raise ValueError(
            f"{base.chrom} {base.label} {panel}: polymorphic count {len(poly)} "
            f"!= expected {EXPECTED_POLYMORPHIC[(base.chrom, base.label, panel)]}"
        )
    if target_sites != EXPECTED_TARGET_MARKERS[(base.chrom, base.label)]:
        raise ValueError(f"{base.chrom} {base.label}: target marker count changed")
    if len(target_poly) != EXPECTED_TARGET_POLYMORPHIC[(base.chrom, base.label, panel)]:
        raise ValueError(
            f"{base.chrom} {base.label} {panel}: target polymorphic count {len(target_poly)} "
            f"!= expected {EXPECTED_TARGET_POLYMORPHIC[(base.chrom, base.label, panel)]}"
        )
    return PanelState(
        base.chrom,
        base.label,
        panel,
        tuple(sequences),
        input_sites,
        target_sites,
        poly,
        target_poly,
    )


def load_inputs() -> Inputs:
    pairs = read_pair_plan()
    maps = {chrom: read_map(chrom) for chrom in CHROMS}
    targets = make_targets(maps)
    oob = {chrom: read_oob(chrom) for chrom in CHROMS}
    donor_ids = oob["chr1A"].donor_ids
    if any(oob[chrom].donor_ids != donor_ids for chrom in CHROMS):
        raise ValueError("OOB donor order differs across chromosomes")
    _check_pair_roster(pairs, donor_ids)

    bases = {}
    for chrom in CHROMS:
        bases[(chrom, "r92_mac2")] = oob[chrom]
        bases[(chrom, "original_mac1")] = read_mac1_vcf(chrom, donor_ids)
    for chrom in CHROMS:
        _check_mac2_subset(bases[(chrom, "r92_mac2")], bases[(chrom, "original_mac1")])
        for base in (bases[(chrom, "r92_mac2")], bases[(chrom, "original_mac1")]):
            if base.markers[0].pos < maps[chrom].rows[0][0] or base.markers[-1].pos > maps[chrom].rows[-1][0]:
                raise ValueError(f"{chrom}: marker outside 51run map")

    source_hashes = {
        "oob_manifest": verify_sha256(OOB_MANIFEST, OOB_MANIFEST_SHA256, "OOB manifest"),
        "ibd85_pair_plan": verify_sha256(IBD85_PLAN, IBD85_PLAN_SHA256, "IBD85 pair plan"),
        "ibdseq_jar": verify_sha256(IBDSEQ_JAR, IBDSEQ_JAR_SHA256, "IBDseq jar"),
        "hap_ibd_jar": verify_sha256(HAP_IBD_JAR, HAP_IBD_JAR_SHA256, "hap-IBD jar"),
    }
    for chrom in CHROMS:
        source_hashes[f"map_{chrom}"] = verify_sha256(
            MAP_ROOT / f"{chrom}.map", MAP_EXPECTED_SHA256[chrom], f"{chrom} map"
        )
        source_hashes[f"mac1_vcf_{chrom}"] = verify_sha256(
            IBD52 / f"{chrom}_official_v1/donor24.vcf.gz",
            MAC1_VCF_EXPECTED_SHA256[chrom],
            f"{chrom} donor24 MAC1 VCF",
        )
    if not JAVA.is_file():
        raise FileNotFoundError(f"Missing Java: {JAVA}")

    panels = {}
    changed_sites = {}
    for (chrom, label), base in bases.items():
        target = targets[chrom]
        positive, changes = copy_sequences(base, target, pairs)
        for key, value in changes.items():
            changed_sites[(chrom, label, key)] = value
        panels[(chrom, label, "original")] = _make_panel_state(
            base, "original", base.sequences, target
        )
        panels[(chrom, label, "positive")] = _make_panel_state(
            base, "positive", positive, target
        )

    return Inputs(
        pairs,
        donor_ids,
        maps,
        targets,
        bases,
        panels,
        changed_sites,
        source_hashes,
    )


# ---------------------------------------------------------------------------
# Runs and command construction


def vcf_name(chrom: str, marker_base: str, panel: str, phased: bool) -> str:
    suffix = ".phased.vcf.gz" if phased else ".vcf.gz"
    return f"{chrom}.{marker_base}.{panel}{suffix}"


def vcf_header(chrom: str) -> Tuple[str, ...]:
    return (
        "##fileformat=VCFv4.2",
        "##source=lr24_ibd_spike_v1",
        f"##contig=<ID={chrom}>",
        '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">',
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t",
    )


def vcf_lines(base: BaseData, sequences: Sequence[str], phased: bool) -> Iterator[str]:
    header = list(vcf_header(base.chrom))
    header[-1] += "\t".join(base.donor_ids)
    for line in header:
        yield line + "\n"
    sep = "|" if phased else "/"
    for j, marker in enumerate(base.markers):
        gts = [f"{s[j]}{sep}{s[j]}" for s in sequences]
        yield (
            "\t".join(
                [
                    marker.chrom,
                    str(marker.pos),
                    marker.ident,
                    marker.ref,
                    marker.alt,
                    ".",
                    ".",
                    ".",
                    "GT",
                ]
                + gts
            )
            + "\n"
        )


def _java_command(caller: str) -> Tuple[str, ...]:
    vecc = [str(JAVA), *JVM_RESOURCE_FLAGS, "-jar"]
    if caller == "hap_ibd":
        return tuple(vecc + [str(HAP_IBD_JAR)])
    if caller == "ibdseq":
        return tuple(vecc + [str(IBDSEQ_JAR)])
    raise ValueError(f"Unknown caller: {caller}")


def command_sha256(command: Sequence[str]) -> str:
    return hashlib.sha256("\0".join(command).encode("utf-8")).hexdigest()


def build_run_specs(inputs: Inputs) -> Tuple[RunSpec, ...]:
    specs = []
    for chrom in CHROMS:
        for marker_base in MARKER_BASES:
            for panel in PANELS:
                for caller in CALLERS:
                    phased = caller == "hap_ibd"
                    input_vcf = RESULT_ROOT / vcf_name(chrom, marker_base, panel, phased)
                    out_name = f"{chrom}.{marker_base}.{panel}.{'hap' if caller == 'hap_ibd' else 'uw'}"
                    out_prefix = RESULT_ROOT / out_name
                    map_arg = ["map=" + str(MAP_ROOT / f"{chrom}.map")] if caller == "hap_ibd" else []
                    command = (
                        _java_command(caller)
                        + (
                            "gt=" + str(input_vcf),
                        )
                        + tuple(map_arg)
                        + (
                            "out=" + str(out_prefix),
                            f"nthreads={THREADS}",
                        )
                    )
                    prefix = Path(str(out_prefix) + CALLER_OUTPUT_SUFFIX[caller])
                    outputs = (
                        prefix,
                        Path(str(out_prefix) + CALLER_HBD_SUFFIX[caller]),
                        Path(str(out_prefix) + ".log"),
                    )
                    if caller == "ibdseq":
                        outputs += (Path(str(out_prefix) + ".r2.filtered"),)
                    run_id = f"{chrom}.{marker_base}.{panel}.{caller}"
                    specs.append(
                        RunSpec(
                            run_id,
                            chrom,
                            marker_base,
                            panel,
                            caller,
                            input_vcf,
                            MAP_ROOT / f"{chrom}.map",
                            out_prefix,
                            outputs,
                            command,
                            command_sha256(command),
                        )
                    )
    if len(specs) != 24:
        raise ValueError(f"Expected 24 caller runs, got {len(specs)}")
    if len({s.run_id for s in specs}) != 24:
        raise ValueError("Duplicate run IDs")
    return tuple(specs)


# ---------------------------------------------------------------------------
# Interval arithmetic and pair metrics


Interval = Tuple[float, float]


def merge_intervals(intervals: Iterable[Interval]) -> Tuple[Interval, ...]:
    cleaned = []
    for start, end in intervals:
        a, b = float(start), float(end)
        if not (math.isfinite(a) and math.isfinite(b)):
            raise ValueError("Non-finite interval")
        if b < a:
            raise ValueError("Interval end before start")
        if b > a:
            cleaned.append((a, b))
    cleaned.sort()
    out = []
    for a, b in cleaned:
        if not out or a > out[-1][1]:
            out.append([a, b])
        elif b > out[-1][1]:
            out[-1][1] = b
    return tuple((a, b) for a, b in out)


def clip_intervals(intervals: Iterable[Interval], start: float, end: float) -> Tuple[Interval, ...]:
    if end <= start:
        return ()
    out = []
    for a, b in merge_intervals(intervals):
        ca, cb = max(a, start), min(b, end)
        if cb > ca:
            out.append((ca, cb))
    return tuple(out)


def union_length(intervals: Iterable[Interval]) -> float:
    return sum(b - a for a, b in merge_intervals(intervals))


def covered_cm(intervals: Iterable[Interval], start: float, end: float) -> float:
    return sum(b - a for a, b in clip_intervals(intervals, start, end))


def intersect_intervals(a: Iterable[Interval], b: Iterable[Interval]) -> Tuple[Interval, ...]:
    left, right = list(merge_intervals(a)), list(merge_intervals(b))
    i = j = 0
    out = []
    while i < len(left) and j < len(right):
        lo = max(left[i][0], right[j][0])
        hi = min(left[i][1], right[j][1])
        if hi > lo:
            out.append((lo, hi))
        if left[i][1] <= right[j][1]:
            i += 1
        else:
            j += 1
    return tuple(out)


def target_boundary_overhang(
    intervals: Iterable[Interval], start: float, end: float
) -> Tuple[float, float, bool]:
    relevant = [(a, b) for a, b in merge_intervals(intervals) if a < end and b > start]
    if not relevant:
        return 0.0, 0.0, False
    left = max(0.0, start - min(a for a, _ in relevant))
    right = max(0.0, max(b for _, b in relevant) - end)
    return left, right, left > EPS and right > EPS


def pair_metrics(
    original: Iterable[Interval],
    positive: Iterable[Interval],
    target_start_cm: float,
    target_end_cm: float,
    changed_sites: int,
) -> Dict[str, object]:
    target_cm = target_end_cm - target_start_cm
    if target_cm <= 0:
        raise ValueError("Target must have positive cM span")
    orig = merge_intervals(original)
    pos = merge_intervals(positive)
    orig_covered = covered_cm(orig, target_start_cm, target_end_cm)
    pos_covered = covered_cm(pos, target_start_cm, target_end_cm)
    shared = covered_cm(
        intersect_intervals(pos, orig), target_start_cm, target_end_cm
    )
    added = max(0.0, pos_covered - shared)
    orig_frac = orig_covered / target_cm
    pos_frac = pos_covered / target_cm
    orig_left, orig_right, orig_both = target_boundary_overhang(
        orig, target_start_cm, target_end_cm
    )
    pos_left, pos_right, pos_both = target_boundary_overhang(
        pos, target_start_cm, target_end_cm
    )
    original_hit = orig_covered > EPS
    positive_hit = pos_covered > EPS
    original_ge50 = orig_frac >= 0.5 - EPS
    positive_ge50 = pos_frac >= 0.5 - EPS
    return {
        "original_total_cm": union_length(orig),
        "positive_total_cm": union_length(pos),
        "original_covered_cm": orig_covered,
        "positive_covered_cm": pos_covered,
        "original_fraction": orig_frac,
        "positive_fraction": pos_frac,
        "added_cm": added,
        "original_left_overhang_cm": orig_left,
        "original_right_overhang_cm": orig_right,
        "positive_left_overhang_cm": pos_left,
        "positive_right_overhang_cm": pos_right,
        "original_both_end_overrun": orig_both,
        "positive_both_end_overrun": pos_both,
        "original_hit": original_hit,
        "positive_hit": positive_hit,
        "original_ge50": original_ge50,
        "positive_ge50": positive_ge50,
        "new_hit": positive_hit and not original_hit,
        "new_ge50": positive_ge50 and not original_ge50,
        "changed_sites": changed_sites,
        "no_genotype_change": changed_sites == 0,
    }


def _get_intervals(callset: CallSet, pair: Tuple[str, str]) -> Tuple[Interval, ...]:
    return callset.intervals.get(pair, ())


def non_target_metrics(
    original: CallSet,
    positive: CallSet,
    target_pairs: Sequence[Tuple[str, str]],
    donor_ids: Sequence[str],
) -> Dict[str, object]:
    intended = set(target_pairs)
    all_pairs = list(itertools.combinations(sorted(donor_ids), 2))
    changed_rows = []
    changed = gained = lost = with_added = with_lost = 0
    added_total = lost_total = 0.0
    for pair in all_pairs:
        if pair in intended:
            continue
        orig = merge_intervals(_get_intervals(original, pair))
        pos = merge_intervals(_get_intervals(positive, pair))
        if orig == pos:
            continue
        changed += 1
        orig_cm, pos_cm = union_length(orig), union_length(pos)
        if orig_cm <= EPS and pos_cm > EPS:
            gained += 1
        if pos_cm <= EPS and orig_cm > EPS:
            lost += 1
        shared = union_length(intersect_intervals(pos, orig))
        added = max(0.0, pos_cm - shared)
        removed = max(0.0, orig_cm - shared)
        if added > EPS:
            with_added += 1
        if removed > EPS:
            with_lost += 1
        added_total += added
        lost_total += removed
        changed_rows.append(
            {
                "pair1": pair[0],
                "pair2": pair[1],
                "original_total_cm": orig_cm,
                "positive_total_cm": pos_cm,
                "added_cm": added,
                "lost_cm": removed,
                "gained_pair": orig_cm <= EPS and pos_cm > EPS,
                "lost_pair": pos_cm <= EPS and orig_cm > EPS,
            }
        )
    return {
        "pairs_total": len(all_pairs) - len(intended),
        "changed_pairs": changed,
        "gained_pairs": gained,
        "lost_pairs": lost,
        "pairs_with_added_interval": with_added,
        "pairs_with_lost_interval": with_lost,
        "added_cm": added_total,
        "lost_cm": lost_total,
        "changed_rows": changed_rows,
    }


# ---------------------------------------------------------------------------
# Caller output parsing


def parse_call_lines(
    lines: Iterable[str],
    caller: str,
    chrom: str,
    donor_ids: Sequence[str],
    gamap: GeneticMap,
    valid_positions: Iterable[int] | None = None,
    hbd_lines_excluded: int = 0,
) -> CallSet:
    valid = set(valid_positions) if valid_positions is not None else None
    known = set(donor_ids)
    raw = self_removed = 0
    unique = set()
    by_pair = {}
    for line in lines:
        if not line.strip() or line.startswith("#"):
            continue
        raw += 1
        fields = line.split()
        if len(fields) != 8:
            raise ValueError(f"{caller}: expected 8 columns, got {len(fields)}")
        s1, h1, s2, h2, chr_out, start_s, end_s, score_s = fields
        if s1 not in known or s2 not in known:
            raise ValueError(f"{caller}: unknown sample")
        if s1 == s2:
            self_removed += 1
            continue
        if chr_out != chrom:
            raise ValueError(f"{caller}: chromosome mismatch")
        if caller == "hap_ibd":
            if h1 not in ("1", "2") or h2 not in ("1", "2"):
                raise ValueError(f"{caller}: hap index must be 1/2")
        elif caller == "ibdseq":
            if h1 != "0" or h2 != "0":
                raise ValueError(f"{caller}: unphased fields must be 0")
        else:
            raise ValueError(f"Unknown caller: {caller}")
        try:
            start_bp, end_bp = int(start_s), int(end_s)
            score = float(score_s)
        except ValueError as exc:
            raise ValueError(f"{caller}: malformed coordinate/score") from exc
        if start_bp > end_bp or not math.isfinite(score) or score < 0:
            raise ValueError(f"{caller}: invalid start/end/score")
        if valid is not None and (start_bp not in valid or end_bp not in valid):
            raise ValueError(f"{caller}: segment endpoint is not an input marker")
        cm_start, cm_end = gamap.cm_at(start_bp), gamap.cm_at(end_bp)
        if caller == "hap_ibd" and abs(score - (cm_end - cm_start)) > HAP_CM_TOLERANCE:
            raise ValueError(f"{caller}: cM field differs from 51run map")
        pair = tuple(sorted((s1, s2)))
        unique.add((pair, start_bp, end_bp, cm_start, cm_end))
        by_pair.setdefault(pair, []).append((cm_start, cm_end))
    intervals = {pair: merge_intervals(values) for pair, values in by_pair.items()}
    return CallSet(
        intervals,
        raw,
        self_removed,
        raw - self_removed - len(unique),
        len(unique),
        hbd_lines_excluded,
    )


def count_hbd_lines(path: Path) -> int:
    if not path.is_file() or path.is_symlink():
        raise FileNotFoundError(f"Missing/unsafe HBD file: {path}")
    opener = gzip.open if path.suffix == ".gz" else open
    with opener(path, "rt") as handle:
        return sum(1 for line in handle if line.strip())


def load_callset(
    spec: RunSpec,
    donor_ids: Sequence[str],
    gamap: GeneticMap,
    valid_positions: Sequence[int],
) -> CallSet:
    path = Path(str(spec.out_prefix) + CALLER_OUTPUT_SUFFIX[spec.caller])
    if not path.is_file() or path.is_symlink():
        raise FileNotFoundError(f"Missing/unsafe caller output: {path}")
    opener = gzip.open if path.suffix == ".gz" else open
    with opener(path, "rt") as handle:
        parsed = parse_call_lines(
            handle,
            spec.caller,
            spec.chrom,
            donor_ids,
            gamap,
            valid_positions=valid_positions,
        )
    hbd = count_hbd_lines(Path(str(spec.out_prefix) + CALLER_HBD_SUFFIX[spec.caller]))
    return replace(parsed, hbd_lines_excluded=hbd)


# ---------------------------------------------------------------------------
# Dry-run and guarded execution


def _expected_output_names(spec: RunSpec) -> Tuple[str, ...]:
    return tuple(str(p) for p in spec.expected_outputs)


def _source_paths() -> Dict[str, Path]:
    out = {
        "oob_manifest": OOB_MANIFEST,
        "ibd85_pair_plan": IBD85_PLAN,
        "ibdseq_jar": IBDSEQ_JAR,
        "hap_ibd_jar": HAP_IBD_JAR,
    }
    for chrom in CHROMS:
        out[f"map_{chrom}"] = MAP_ROOT / f"{chrom}.map"
        out[f"mac1_vcf_{chrom}"] = IBD52 / f"{chrom}_official_v1/donor24.vcf.gz"
    return out


def dry_payload(inputs: Inputs) -> Dict[str, object]:
    specs = build_run_specs(inputs)
    targets = []
    for chrom in CHROMS:
        target = inputs.targets[chrom]
        targets.append(
            {
                "chrom": chrom,
                "start_bp": target.start_bp,
                "end_bp": target.end_bp,
                "start_cm": target.start_cm,
                "end_cm": target.end_cm,
                "span_cm": target.span_cm,
                "target_cm": TARGET_CM,
            }
        )
    pairs = [
        {"area": p.area, "copy_source": p.source, "copy_recipient": p.recipient}
        for p in inputs.pairs
    ]
    marker_stats = {}
    for chrom in CHROMS:
        for label in MARKER_BASES:
            for panel in PANELS:
                panel_state = inputs.panels[(chrom, label, panel)]
                marker_stats[f"{chrom}.{label}.{panel}"] = {
                    "input_sites": panel_state.input_sites,
                    "target_sites": panel_state.target_sites,
                    "polymorphic_sites": len(panel_state.poly_positions),
                    "target_polymorphic_sites": len(panel_state.target_poly_positions),
                    "minalleles_removed_total": panel_state.input_sites - len(panel_state.poly_positions),
                    "minalleles_removed_target": panel_state.target_sites - len(panel_state.target_poly_positions),
                }
    zero_pairs = [
        {
            "chrom": chrom,
            "marker_base": label,
            "copy_source": p.source,
            "copy_recipient": p.recipient,
            "changed_sites_4cm": inputs.changed_sites[(chrom, label, p.key)],
        }
        for (chrom, label) in [(c, b) for c in CHROMS for b in MARKER_BASES]
        for p in inputs.pairs
        if inputs.changed_sites[(chrom, label, p.key)] == 0
    ]
    runs = []
    for spec in specs:
        runs.append(
            {
                "run_id": spec.run_id,
                "chrom": spec.chrom,
                "marker_base": spec.marker_base,
                "panel": spec.panel,
                "caller": spec.caller,
                "input_vcf": str(spec.input_vcf),
                "map": str(spec.map_path),
                "out_prefix": str(spec.out_prefix),
                "expected_outputs": _expected_output_names(spec),
                "command": list(spec.command),
                "command_sha256": spec.command_sha256,
                "needs_explicit_running_gate": True,
            }
        )
    return {
        "schema": "lr24_ibd_spike_dry_v1",
        "mode": "dry",
        "caller_invoked": False,
        "result_root": str(RESULT_ROOT),
        "result_root_exists": RESULT_ROOT.exists() or RESULT_ROOT.is_symlink(),
        "run_count": len(specs),
        "expected_run_count": 24,
        "marker_classes": {
            "r92_mac2": "R92 whole-window MAC2 marker universe (24 donors)",
            "original_mac1": "original 24-donor MAC1 window marker universe (52run donor-only VCF)",
        },
        "donor_ids": list(inputs.donor_ids),
        "pairs": pairs,
        "targets": targets,
        "marker_stats": marker_stats,
        "zero_change_target_pairs": zero_pairs,
        "source_hashes": dict(inputs.source_hashes),
        "source_paths": {k: str(v) for k, v in _source_paths().items()},
        "resource_limits": RESOURCE_LIMITS,
        "ld_semantics": IBDSEQ_LD_SEMANTICS,
        "pre_call_sha256_roles": ["jar", "map", "input_vcf", "pair_plan", "runner"],
        "validation": {
            "exactly_12_disjoint_fixed_pairs": True,
            "each_donor_used_once": True,
            "no_self_pairs": True,
            "same_24_donor_ids": True,
            "all_genotypes_binary_homozygous": True,
            "mac2_markers_subset_of_original_mac1": True,
            "mac2_marker_identity_or_allele_mismatches": 0,
            "target_endpoints_shared_by_both_bases": True,
            "target_endpoints_same_4cm_map_rule": True,
            "hap_ibd_phased_only_0p0_or_1p1": True,
            "source_hashes_verified": True,
            "result_directory_never_created_by_dry": True,
        },
        "limitations": [
            "No caller is executed by dry; no LD retention is measured until run.",
            "IBDseq r1206 semantics: .r2.filtered lists excluded correlated markers; LD-thinned is the retained marker count.",
            "IBDseq minalleles (default 2) is a separate pre-LD filter and uses allele copy counts; one 1/1 donor contributes two copies.",
            "MAC2 markers were selected by marker polymorphism, not by caller result.",
            "Natural IBD/sharing is not a truth set; no population false-positive rate is estimated.",
        ],
        "runs": runs,
    }


def _open_exclusive(path: Path, binary: bool = False):
    if path.is_symlink() or path.exists():
        raise FileExistsError(f"Refusing to overwrite or follow symlink: {path}")
    flags = os.O_CREAT | os.O_EXCL | os.O_WRONLY
    if hasattr(os, "O_NOFOLLOW"):
        flags |= os.O_NOFOLLOW
    fd = os.open(path, flags, 0o600)
    if binary:
        return os.fdopen(fd, "wb")
    return os.fdopen(fd, "w", encoding="utf-8", newline="")


def _write_json_exclusive(path: Path, obj: object) -> None:
    with _open_exclusive(path) as handle:
        json.dump(obj, handle, indent=2, sort_keys=True)
        handle.write("\n")


def _write_text_exclusive(path: Path, text: str) -> None:
    with _open_exclusive(path) as handle:
        handle.write(text)


def _write_vcf(path: Path, base: BaseData, sequences: Sequence[str], phased: bool) -> None:
    if path.is_symlink() or path.exists():
        raise FileExistsError(f"Refusing to overwrite or follow symlink: {path}")
    raw = _open_exclusive(path, binary=True)
    with raw, gzip.GzipFile(fileobj=raw, mode="wb", compresslevel=6, mtime=0) as gz:
        for line in vcf_lines(base, sequences, phased):
            gz.write(line.encode("utf-8"))


def _read_time_report(path: Path) -> Dict[str, object]:
    text = path.read_text()
    rss = re.search(r"Maximum resident set size \(kbytes\):\s*(\d+)", text)
    elapsed = re.search(r"Elapsed \(wall clock\) time.*?:\s*([0-9:.]+)", text)
    if not rss or not elapsed:
        raise ValueError(f"Incomplete resource report: {path}")
    return {
        "max_rss_kb": int(rss.group(1)),
        "elapsed_time_text": elapsed.group(1),
    }


def _pre_call_verify(
    spec: RunSpec,
    expected_input_vcf_sha256: str,
    expected_runner_sha256: str,
) -> Dict[str, str]:
    if spec.caller == "hap_ibd":
        jar_path, jar_sha256 = HAP_IBD_JAR, HAP_IBD_JAR_SHA256
    elif spec.caller == "ibdseq":
        jar_path, jar_sha256 = IBDSEQ_JAR, IBDSEQ_JAR_SHA256
    else:
        raise ValueError(f"Unknown caller: {spec.caller}")
    checks = (
        ("jar", jar_path, jar_sha256),
        ("map", spec.map_path, MAP_EXPECTED_SHA256[spec.chrom]),
        ("input_vcf", spec.input_vcf, expected_input_vcf_sha256),
        ("pair_plan", IBD85_PLAN, IBD85_PLAN_SHA256),
        ("runner", Path(__file__).resolve(), expected_runner_sha256),
    )
    verified = {}
    for role, path, expected in checks:
        if path.is_symlink():
            raise ValueError(f"Refusing symlink for pre-call {role}: {path}")
        verified[role] = verify_sha256(path, expected, f"pre-call {role}")
    return verified


def _child_limits() -> None:
    resource.setrlimit(
        resource.RLIMIT_AS,
        (MAX_ADDRESS_SPACE_BYTES, MAX_ADDRESS_SPACE_BYTES),
    )


def _terminate_process_group(proc: subprocess.Popen) -> int:
    try:
        os.killpg(proc.pid, signal.SIGTERM)
    except ProcessLookupError:
        pass
    returncode = None
    try:
        returncode = proc.wait(timeout=CALL_KILL_GRACE_SECONDS)
    except subprocess.TimeoutExpired:
        pass
    # The time wrapper may exit on TERM while its Java child still runs.  Always
    # hit the whole group, then reap the direct child if it is still alive.
    try:
        os.killpg(proc.pid, signal.SIGKILL)
    except ProcessLookupError:
        pass
    if returncode is None:
        return proc.wait()
    return returncode


def _run_bounded(wrapper: Sequence[str], out, err) -> Tuple[int, bool]:
    proc = subprocess.Popen(
        list(wrapper),
        stdout=out,
        stderr=err,
        env=os.environ.copy(),
        preexec_fn=_child_limits,
        start_new_session=True,
    )
    try:
        return proc.wait(timeout=CALL_TIMEOUT_SECONDS), False
    except subprocess.TimeoutExpired:
        return _terminate_process_group(proc), True


def _run_one(spec: RunSpec) -> Dict[str, object]:
    if spec.caller not in ("hap_ibd", "ibdseq"):
        raise ValueError("Unknown caller")
    for p in spec.expected_outputs:
        if p.is_symlink() or p.exists():
            raise FileExistsError(f"Pre-existing caller output: {p}")
    time_path = Path(str(spec.out_prefix) + ".time")
    stdout_path = Path(str(spec.out_prefix) + ".stdout")
    stderr_path = Path(str(spec.out_prefix) + ".stderr")
    for p in (time_path, stdout_path, stderr_path):
        if p.is_symlink() or p.exists():
            raise FileExistsError(f"Pre-existing run log: {p}")
    wrapper = [str(TIME_BIN), "-v", "-o", str(time_path), *spec.command]
    started = time.monotonic()
    with _open_exclusive(stdout_path, binary=True) as out, _open_exclusive(stderr_path, binary=True) as err:
        returncode, timed_out = _run_bounded(wrapper, out, err)
    elapsed = time.monotonic() - started
    if time_path.is_file():
        try:
            resource_info = _read_time_report(time_path)
        except ValueError as exc:
            resource_info = {"error": str(exc)}
    else:
        resource_info = {}
    result = {
        "run_id": spec.run_id,
        "caller": spec.caller,
        "exit_code": returncode,
        "timed_out": timed_out,
        "timeout_seconds": CALL_TIMEOUT_SECONDS,
        "hard_address_space_bytes": MAX_ADDRESS_SPACE_BYTES,
        "input_vcf": str(spec.input_vcf),
        "input_vcf_sha256": sha256_file(spec.input_vcf),
        "map_sha256": MAP_EXPECTED_SHA256[spec.chrom],
        "command": list(spec.command),
        "command_sha256": spec.command_sha256,
        "wrapper_command": wrapper,
        "elapsed_seconds": elapsed,
        "resource": resource_info,
        "stdout": str(stdout_path),
        "stderr": str(stderr_path),
        "time_report": str(time_path),
    }
    if timed_out:
        result["status"] = "failed_timeout"
    elif returncode != 0:
        result["status"] = "failed"
    else:
        missing = [str(p) for p in spec.expected_outputs if not p.is_file() or p.is_symlink()]
        if missing:
            result["status"] = "failed_missing_output"
            result["missing_outputs"] = missing
        elif not resource_info or "max_rss_kb" not in resource_info:
            result["status"] = "failed_missing_resource"
        elif int(resource_info["max_rss_kb"]) > MAX_RSS_KB:
            result["status"] = "failed_resource_limit"
        else:
            result["status"] = "ok"
    return result


def _execute_checked_sequence(
    specs: Sequence[RunSpec],
    pre_call_check: Callable[[RunSpec], Dict[str, str]],
    run_one: Callable[[RunSpec], Dict[str, object]],
    marker_check: Callable[[RunSpec], Dict[str, object]],
    call_parse: Callable[[RunSpec], CallSet],
    record_sink: Callable[[Dict[str, object]], None],
) -> Dict[str, object]:
    records: list = []
    validated: Dict[str, Tuple[CallSet, Dict[str, object]]] = {}

    def fail(record: Dict[str, object]) -> Dict[str, object]:
        records.append(record)
        record_sink(record)
        return {
            "status": "failed",
            "failed_run": record,
            "records": records,
            "validated": validated,
        }

    for spec in specs:
        try:
            pre_verified = pre_call_check(spec)
        except Exception as exc:
            return fail(
                {
                    "run_id": spec.run_id,
                    "caller": spec.caller,
                    "status": "failed_pre_call_sha256",
                    "error": f"{type(exc).__name__}: {exc}",
                }
            )
        try:
            record = dict(run_one(spec))
        except Exception as exc:
            return fail(
                {
                    "run_id": spec.run_id,
                    "caller": spec.caller,
                    "status": "failed_launch",
                    "error": f"{type(exc).__name__}: {exc}",
                }
            )
        record["pre_call_sha256"] = pre_verified
        if record.get("status") != "ok":
            return fail(record)
        try:
            marker_stats = marker_check(spec)
        except Exception as exc:
            record["status"] = "failed_marker_log"
            record["validation_error"] = f"{type(exc).__name__}: {exc}"
            return fail(record)
        record["marker_stats"] = marker_stats
        try:
            callset = call_parse(spec)
        except Exception as exc:
            record["status"] = "failed_call_output"
            record["validation_error"] = f"{type(exc).__name__}: {exc}"
            return fail(record)
        record["call_stats"] = _calls_meta(callset)
        validated[spec.run_id] = (callset, marker_stats)
        records.append(record)
        record_sink(record)
    return {
        "status": "complete",
        "records": records,
        "validated": validated,
    }


def _prefix_for_panel(chrom: str, marker_base: str, panel: str, caller: str) -> Path:
    name = f"{chrom}.{marker_base}.{panel}.{'hap' if caller == 'hap_ibd' else 'uw'}"
    return RESULT_ROOT / name


def _parse_log_marker_counts(path: Path) -> Dict[str, int]:
    text = path.read_text()
    out = {}
    for key, pattern in {
        "samples": r"^\s*samples\s*:\s*(\d+)",
        "markers": r"^\s*markers\s*:\s*(\d+)",
        "minalleles": r"^\s*>=\s*minalleles\s*:\s*(\d+)",
        "ld_thinned": r"^\s*LD-thinned\s*:\s*(\d+)",
    }.items():
        m = re.search(pattern, text, re.M)
        if m:
            out[key] = int(m.group(1))
    return out


def _marker_stats_for_ibdseq(
    panel: PanelState,
    base: BaseData,
    log_path: Path,
    filtered_path: Path,
) -> Dict[str, object]:
    log = _parse_log_marker_counts(log_path)
    if filtered_path.is_symlink() or not filtered_path.is_file():
        raise FileNotFoundError(f"Missing/unsafe IBDseq filtered markers: {filtered_path}")
    if "markers" not in log or "minalleles" not in log or "ld_thinned" not in log:
        raise ValueError(f"Incomplete IBDseq marker log: {log_path}")
    if log.get("samples") != 24:
        raise ValueError("IBDseq caller sample count != 24")
    if log["markers"] != len(base.markers):
        raise ValueError("IBDseq caller markers != VCF markers")
    if log["minalleles"] != len(panel.poly_positions):
        raise ValueError("IBDseq minalleles != panel polymorphic markers")
    if log["minalleles"] > log["markers"]:
        raise ValueError("IBDseq minalleles exceeds initial markers")
    minalleles_removed_total = log["markers"] - log["minalleles"]
    target_start, target_end = TARGET_BP[panel.chrom]
    target_sites = sum(target_start <= m.pos <= target_end for m in base.markers)
    minalleles_removed_target = target_sites - len(panel.target_poly_positions)
    if not (0 <= minalleles_removed_target <= minalleles_removed_total):
        raise ValueError("IBDseq target minalleles removals out of range")
    by_pos = {m.pos: (m.chrom, m.pos, m.ident, m.ref, m.alt) for m in base.markers}
    poly_keys = {by_pos[p] for p in panel.poly_positions}
    filtered = set()
    with filtered_path.open() as handle:
        for line in handle:
            if not line.strip():
                continue
            fields = line.split()
            if len(fields) != 5:
                raise ValueError("Malformed IBDseq .r2.filtered row")
            try:
                key = (fields[0], int(fields[1]), fields[2], fields[3], fields[4])
            except ValueError as exc:
                raise ValueError("Malformed IBDseq .r2.filtered position") from exc
            if key in filtered:
                raise ValueError("Duplicate IBDseq .r2.filtered marker")
            filtered.add(key)
    if not filtered <= poly_keys:
        raise ValueError("IBDseq filtered marker set is not a subset of polymorphic markers")
    if len(filtered) != len(poly_keys) - log["ld_thinned"]:
        raise ValueError("IBDseq LD-thinned count differs from .r2.filtered")
    retained = poly_keys - filtered
    target = panel.chrom, panel.marker_base, panel.panel
    t_start, t_end = TARGET_BP[target[0]]
    target_retained = sum(t_start <= key[1] <= t_end for key in retained)
    return {
        "caller_log_markers": log["markers"],
        "caller_reported_minalleles": log["minalleles"],
        "minalleles_removed_total": minalleles_removed_total,
        "minalleles_removed_target": minalleles_removed_target,
        "minalleles_filter_role": IBDSEQ_MIN_ALLELES_ROLE,
        "polymorphic_sites": len(poly_keys),
        "target_polymorphic_sites": len(panel.target_poly_positions),
        "ld_removed_total": len(filtered),
        "ld_retained_total": len(retained),
        "ld_removed_target": sum(t_start <= key[1] <= t_end for key in filtered),
        "ld_retained_target": target_retained,
        "usable_target_markers": target_retained,
        "r2_filtered_file_role": IBDSEQ_R2_FILTERED_ROLE,
        "ld_thinned_log_role": IBDSEQ_LD_THINNED_ROLE,
    }


def _marker_stats_for_hap(panel: PanelState, log_path: Path) -> Dict[str, object]:
    log = _parse_log_marker_counts(log_path)
    if "markers" not in log:
        raise ValueError(f"Incomplete hap-IBD marker log: {log_path}")
    if log.get("samples") != 24:
        raise ValueError("hap-IBD caller sample count != 24")
    if log["markers"] != len(panel.poly_positions):
        raise ValueError("hap-IBD caller markers != panel polymorphic markers")
    return {
        "caller_log_markers": log["markers"],
        "minalleles_removed_total": None,
        "minalleles_removed_target": None,
        "minalleles_filter_role": None,
        "polymorphic_sites": len(panel.poly_positions),
        "target_polymorphic_sites": len(panel.target_poly_positions),
        "ld_removed_total": None,
        "ld_retained_total": None,
        "ld_removed_target": None,
        "ld_retained_target": None,
        "usable_target_markers": len(panel.target_poly_positions),
        "r2_filtered_file_role": None,
        "ld_thinned_log_role": None,
    }


def _low_power(caller: str, stats: Mapping[str, object]) -> Tuple[bool, str | None]:
    usable = int(stats["usable_target_markers"])
    if usable >= MIN_POWER_MARKERS:
        return False, None
    if caller == "hap_ibd":
        return True, "target polymorphic markers below hap-IBD default min-markers=100"
    return True, "descriptive low-marker flag (<100) for IBDseq; not a parameter change"


def _marker_stats_for_spec(
    inputs: Inputs,
    spec: RunSpec,
) -> Dict[str, object]:
    panel = inputs.panels[(spec.chrom, spec.marker_base, spec.panel)]
    base = inputs.bases[(spec.chrom, spec.marker_base)]
    log_path = Path(str(spec.out_prefix) + ".log")
    filtered_path = Path(str(spec.out_prefix) + ".r2.filtered")
    if spec.caller == "ibdseq":
        marker_stats = _marker_stats_for_ibdseq(panel, base, log_path, filtered_path)
    else:
        marker_stats = _marker_stats_for_hap(panel, log_path)
    marker_stats.update(
        {
            "chrom": spec.chrom,
            "marker_base": spec.marker_base,
            "panel": spec.panel,
            "caller": spec.caller,
            "input_sites": panel.input_sites,
            "target_sites": panel.target_sites,
            "low_power": False,
        }
    )
    marker_stats["low_power"], marker_stats["low_power_reason"] = _low_power(
        spec.caller, marker_stats
    )
    return marker_stats


def _load_callset_for_spec(inputs: Inputs, spec: RunSpec) -> CallSet:
    base = inputs.bases[(spec.chrom, spec.marker_base)]
    valid_positions = [m.pos for m in base.markers]
    gamap = inputs.maps[spec.chrom]
    return load_callset(spec, inputs.donor_ids, gamap, valid_positions)


def _collect_run(
    inputs: Inputs,
    spec: RunSpec,
) -> Tuple[CallSet, Dict[str, object]]:
    marker_stats = _marker_stats_for_spec(inputs, spec)
    callset = _load_callset_for_spec(inputs, spec)
    return callset, marker_stats


def _aggregate_target_pairs(
    original: CallSet,
    positive: CallSet,
    inputs: Inputs,
    chrom: str,
    marker_base: str,
) -> Tuple[list, Dict[str, object]]:
    target = inputs.targets[chrom]
    rows = []
    counts = {
        "target_pairs": len(inputs.pairs),
        "original_ge50_pairs": 0,
        "positive_ge50_pairs": 0,
        "original_hit_pairs": 0,
        "positive_hit_pairs": 0,
        "new_hit_pairs": 0,
        "new_ge50_pairs": 0,
        "no_genotype_change_pairs": 0,
        "positive_both_end_overrun_pairs": 0,
        "original_both_end_overrun_pairs": 0,
    }
    for pair in inputs.pairs:
        metrics = pair_metrics(
            _get_intervals(original, pair.key),
            _get_intervals(positive, pair.key),
            target.start_cm,
            target.end_cm,
            inputs.changed_sites[(chrom, marker_base, pair.key)],
        )
        rows.append({"area": pair.area, "copy_source": pair.source, "copy_recipient": pair.recipient, **metrics})
        for key in (
            "original_ge50",
            "positive_ge50",
            "original_hit",
            "positive_hit",
            "new_hit",
            "new_ge50",
            "no_genotype_change",
            "positive_both_end_overrun",
            "original_both_end_overrun",
        ):
            if metrics[key]:
                counts[key + "_pairs"] += 1
    return rows, counts


def _calls_meta(callset: CallSet) -> Dict[str, object]:
    return {
        "raw_lines": callset.raw_lines,
        "self_removed": callset.self_removed,
        "folded_duplicate_rows": callset.folded_duplicate_rows,
        "distinct_pair_segments": callset.distinct_pair_segments,
        "hbd_lines_excluded": callset.hbd_lines_excluded,
        "pairs_with_calls": len(callset.intervals),
        "total_union_cm": sum(union_length(v) for v in callset.intervals.values()),
    }


def summarize_results(
    inputs: Inputs,
    specs: Sequence[RunSpec],
    precomputed: Mapping[str, Tuple[CallSet, Dict[str, object]]] | None = None,
) -> Tuple[Dict[str, object], list, list, list]:
    run_records = []
    callsets = {}
    marker_rows = []
    for spec in specs:
        if precomputed is not None:
            if spec.run_id not in precomputed:
                raise ValueError(f"Missing precomputed validation: {spec.run_id}")
            callset, marker_stats = precomputed[spec.run_id]
        else:
            callset, marker_stats = _collect_run(inputs, spec)
        callsets[(spec.chrom, spec.marker_base, spec.panel, spec.caller)] = callset
        marker_rows.append(
            {
                "run_id": spec.run_id,
                "chrom": spec.chrom,
                "marker_base": spec.marker_base,
                "panel": spec.panel,
                "caller": spec.caller,
                **marker_stats,
                **_calls_meta(callset),
            }
        )
        run_records.append(
            {
                "run_id": spec.run_id,
                "chrom": spec.chrom,
                "marker_base": spec.marker_base,
                "panel": spec.panel,
                "caller": spec.caller,
                "input_vcf": str(spec.input_vcf),
                "input_vcf_sha256": sha256_file(spec.input_vcf),
                "map": str(spec.map_path),
                "map_sha256": MAP_EXPECTED_SHA256[spec.chrom],
                "command": list(spec.command),
                "command_sha256": spec.command_sha256,
            }
        )

    groups = []
    pair_rows = []
    non_target_rows = []
    for chrom in CHROMS:
        for marker_base in MARKER_BASES:
            for caller in CALLERS:
                orig = callsets[(chrom, marker_base, "original", caller)]
                pos = callsets[(chrom, marker_base, "positive", caller)]
                target_rows, counts = _aggregate_target_pairs(orig, pos, inputs, chrom, marker_base)
                nt = non_target_metrics(orig, pos, [p.key for p in inputs.pairs], inputs.donor_ids)
                for row in target_rows:
                    pair_rows.append(
                        {"chrom": chrom, "marker_base": marker_base, "caller": caller, **row}
                    )
                for row in nt["changed_rows"]:
                    non_target_rows.append(
                        {"chrom": chrom, "marker_base": marker_base, "caller": caller, **row}
                    )
                nontarget_summary = {k: v for k, v in nt.items() if k != "changed_rows"}
                low_orig = next(
                    r for r in marker_rows
                    if (r["chrom"], r["marker_base"], r["panel"], r["caller"]) == (chrom, marker_base, "original", caller)
                )
                low_pos = next(
                    r for r in marker_rows
                    if (r["chrom"], r["marker_base"], r["panel"], r["caller"]) == (chrom, marker_base, "positive", caller)
                )
                groups.append(
                    {
                        "chrom": chrom,
                        "marker_base": marker_base,
                        "caller": caller,
                        "target_aggregate": counts,
                        "non_target_aggregate": nontarget_summary,
                        "original_call_stats": _calls_meta(orig),
                        "positive_call_stats": _calls_meta(pos),
                        "original_low_power": low_orig["low_power"],
                        "positive_low_power": low_pos["low_power"],
                        "target_pair_metrics": target_rows,
                    }
                )
    summary = {
        "schema": "lr24_ibd_spike_summary_v1",
        "status": "complete",
        "result_root": str(RESULT_ROOT),
        "targets": [
            {
                "chrom": chrom,
                "start_bp": inputs.targets[chrom].start_bp,
                "end_bp": inputs.targets[chrom].end_bp,
                "start_cm": inputs.targets[chrom].start_cm,
                "end_cm": inputs.targets[chrom].end_cm,
                "span_cm": inputs.targets[chrom].span_cm,
            }
            for chrom in CHROMS
        ],
        "pairs": [
            {"area": p.area, "copy_source": p.source, "copy_recipient": p.recipient}
            for p in inputs.pairs
        ],
        "source_hashes": dict(inputs.source_hashes),
        "marker_classes": {
            "r92_mac2": "R92 whole-window MAC2 marker universe (24 donors)",
            "original_mac1": "original 24-donor MAC1 window marker universe (52run donor-only VCF)",
        },
        "groups": groups,
        "runs": run_records,
        "caller_defaults": {
            "hap_ibd": "official hap-ibd.jar defaults; only nthreads=2 supplied",
            "ibdseq": "official ibdseq r1206 defaults; only nthreads=2 supplied",
        },
        "limitations": [
            "No natural IBD truth set; engineered positives are not population calibration.",
            "Background/non-target changes are reported, not treated as false positives or true negatives.",
            "A pair with zero changed sites (for example chr1A R92 MAC2 Americas) is not an engineered perturbation at that marker base.",
            "Low-power flags are descriptive; hap-IBD's min-markers=100 is a hard caller threshold, while the IBDseq <100 flag does not alter caller defaults.",
            "IBDseq r1206 source semantics: .r2.filtered lists excluded correlated markers; the log LD-thinned count is retained markers after thinning.",
            "IBDseq minalleles filtering is reported separately from LD thinning; default minalleles=2 uses allele copy counts, so a single 1/1 donor contributes two.",
            "Marker counts and LD retention are based on the supplied 24 homozygotes and 51run map; no external validation data are used.",
        ],
    }
    return summary, pair_rows, non_target_rows, marker_rows


def _write_tsv(path: Path, rows: Sequence[Mapping[str, object]], fields: Sequence[str]) -> None:
    with _open_exclusive(path) as handle:
        writer = csv.DictWriter(handle, fieldnames=fields, delimiter="\t", extrasaction="ignore")
        writer.writeheader()
        for row in rows:
            formatted = {}
            for key in fields:
                value = row.get(key, "")
                if isinstance(value, float):
                    formatted[key] = f"{value:.9f}"
                elif value is None:
                    formatted[key] = "NA"
                else:
                    formatted[key] = value
            writer.writerow(formatted)


def execute_approved_run() -> Dict[str, object]:
    inputs = load_inputs()
    specs = build_run_specs(inputs)
    runner_sha256 = sha256_file(Path(__file__).resolve())
    if RESULT_ROOT.is_symlink() or RESULT_ROOT.exists():
        raise FileExistsError(f"Refusing to reuse result directory: {RESULT_ROOT}")
    if RESULT_ROOT.parent.resolve() != RUN_ROOT.resolve():
        raise ValueError("Unexpected result parent directory")
    os.mkdir(RESULT_ROOT, 0o700)

    written = set()
    for chrom in CHROMS:
        for marker_base in MARKER_BASES:
            for panel in PANELS:
                base = inputs.bases[(chrom, marker_base)]
                state = inputs.panels[(chrom, marker_base, panel)]
                for phased in (False, True):
                    path = RESULT_ROOT / vcf_name(chrom, marker_base, panel, phased)
                    _write_vcf(path, base, state.sequences, phased)
                    written.add(str(path))
    input_hashes_by_path = {s.input_vcf: sha256_file(s.input_vcf) for s in specs}

    prepared = {
        "schema": "lr24_ibd_spike_prepared_v1",
        "status": "running",
        "result_root": str(RESULT_ROOT),
        "runner_sha256": runner_sha256,
        "donor_ids": list(inputs.donor_ids),
        "pairs": [
            {"area": p.area, "copy_source": p.source, "copy_recipient": p.recipient}
            for p in inputs.pairs
        ],
        "targets": [
            {
                "chrom": chrom,
                "start_bp": TARGET_BP[chrom][0],
                "end_bp": TARGET_BP[chrom][1],
                "start_cm": inputs.targets[chrom].start_cm,
                "end_cm": inputs.targets[chrom].end_cm,
                "span_cm": inputs.targets[chrom].span_cm,
            }
            for chrom in CHROMS
        ],
        "source_hashes": dict(inputs.source_hashes),
        "source_paths": {k: str(v) for k, v in _source_paths().items()},
        "input_vcf_sha256": {
            p.name: input_hashes_by_path[p] for p in sorted(input_hashes_by_path)
        },
        "resource_limits": RESOURCE_LIMITS,
        "ld_semantics": IBDSEQ_LD_SEMANTICS,
        "pre_call_sha256_roles": ["jar", "map", "input_vcf", "pair_plan", "runner"],
        "runs": [
            {
                "run_id": s.run_id,
                "caller": s.caller,
                "chrom": s.chrom,
                "marker_base": s.marker_base,
                "panel": s.panel,
                "input_vcf": str(s.input_vcf),
                "input_vcf_sha256": input_hashes_by_path[s.input_vcf],
                "map": str(s.map_path),
                "out_prefix": str(s.out_prefix),
                "expected_outputs": [str(p) for p in s.expected_outputs],
                "command": list(s.command),
                "command_sha256": s.command_sha256,
            }
            for s in specs
        ],
        "defaults_policy": {
            "hap_ibd": "official hap-ibd.jar defaults; only nthreads=2 set",
            "ibdseq": "official ibdseq r1206 defaults; only nthreads=2 set",
        },
    }
    _write_json_exclusive(RESULT_ROOT / "prepared_manifest.json", prepared)

    checked = _execute_checked_sequence(
        specs,
        pre_call_check=lambda s: _pre_call_verify(
            s, input_hashes_by_path[s.input_vcf], runner_sha256
        ),
        run_one=_run_one,
        marker_check=lambda s: _marker_stats_for_spec(inputs, s),
        call_parse=lambda s: _load_callset_for_spec(inputs, s),
        record_sink=lambda record: _write_json_exclusive(
            RESULT_ROOT / f"run.{record['run_id']}.json", record
        ),
    )
    run_records = checked["records"]
    if checked["status"] != "complete":
        failed = checked["failed_run"]
        failure = {
            "schema": "lr24_ibd_spike_failure_v1",
            "status": failed.get("status", "failed"),
            "result_root": str(RESULT_ROOT),
            "runner_sha256": runner_sha256,
            "failed_run": failed,
            "completed_run_ids": [
                r["run_id"] for r in run_records if r.get("status") == "ok"
            ],
            "validated_run_ids": sorted(checked["validated"]),
        }
        _write_json_exclusive(RESULT_ROOT / "failure.json", failure)
        raise RuntimeError(
            f"Run failed and execution stopped: {failed.get('run_id')} "
            f"({failed.get('status', 'failed')})"
        )

    summary, pair_rows, non_target_rows, marker_rows = summarize_results(
        inputs, specs, checked["validated"]
    )
    summary["runs"] = run_records
    summary["resource_limits"] = RESOURCE_LIMITS
    summary["ld_semantics"] = IBDSEQ_LD_SEMANTICS
    pair_fields = [
        "chrom", "marker_base", "caller", "area", "copy_source", "copy_recipient",
        "changed_sites", "no_genotype_change", "original_total_cm", "positive_total_cm",
        "original_covered_cm", "positive_covered_cm", "original_fraction", "positive_fraction",
        "added_cm", "original_left_overhang_cm", "original_right_overhang_cm",
        "positive_left_overhang_cm", "positive_right_overhang_cm",
        "original_both_end_overrun", "positive_both_end_overrun",
        "original_hit", "positive_hit", "original_ge50", "positive_ge50",
        "new_hit", "new_ge50",
    ]
    non_target_fields = [
        "chrom", "marker_base", "caller", "pair1", "pair2", "original_total_cm",
        "positive_total_cm", "added_cm", "lost_cm", "gained_pair", "lost_pair",
    ]
    marker_fields = [
        "run_id", "chrom", "marker_base", "panel", "caller", "input_sites", "target_sites",
        "polymorphic_sites", "target_polymorphic_sites", "caller_log_markers",
        "caller_reported_minalleles", "minalleles_removed_total",
        "minalleles_removed_target", "minalleles_filter_role",
        "ld_removed_total", "ld_retained_total",
        "ld_removed_target", "ld_retained_target", "usable_target_markers",
        "r2_filtered_file_role", "ld_thinned_log_role",
        "low_power", "low_power_reason", "raw_lines", "self_removed",
        "folded_duplicate_rows", "distinct_pair_segments", "hbd_lines_excluded",
        "pairs_with_calls", "total_union_cm",
    ]
    manifest = {
        "schema": "lr24_ibd_spike_manifest_v1",
        "status": "complete",
        "result_root": str(RESULT_ROOT),
        "runner_sha256": runner_sha256,
        "created_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
        "source_hashes": dict(inputs.source_hashes),
        "input_vcf_sha256": {
            p.name: sha256_file(p) for p in sorted(Path(p) for p in written)
        },
        "resource_limits": RESOURCE_LIMITS,
        "ld_semantics": IBDSEQ_LD_SEMANTICS,
        "pre_call_sha256_roles": ["jar", "map", "input_vcf", "pair_plan", "runner"],
        "runs": run_records,
        "summary": "summary.json",
        "tables": {
            "pair_metrics": "pair_metrics.tsv",
            "non_target_changes": "non_target_changes.tsv",
            "marker_stats": "marker_stats.tsv",
        },
        "result_files_committed_exclusively": True,
        "caller_defaults": summary["caller_defaults"],
    }
    _write_json_exclusive(RESULT_ROOT / "summary.json", summary)
    _write_tsv(RESULT_ROOT / "pair_metrics.tsv", pair_rows, pair_fields)
    _write_tsv(RESULT_ROOT / "non_target_changes.tsv", non_target_rows, non_target_fields)
    _write_tsv(RESULT_ROOT / "marker_stats.tsv", marker_rows, marker_fields)
    _write_json_exclusive(RESULT_ROOT / "manifest.json", manifest)
    return {
        "status": "complete",
        "result_root": str(RESULT_ROOT),
        "summary": str(RESULT_ROOT / "summary.json"),
        "run_count": len(run_records),
    }


def main(argv: Sequence[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    sub = parser.add_subparsers(dest="command", required=True)
    sub.add_parser("dry", help="validate inputs and print the 24-run plan without writing/calling")
    run_parser = sub.add_parser("run", help="execute all 24 caller runs into the new ibd_spike_v1")
    run_parser.add_argument(
        "--approved-create-result-dir",
        action="store_true",
        help="required explicit gate before creating the new result directory and running callers",
    )
    args = parser.parse_args(argv)
    if args.command == "dry":
        inputs = load_inputs()
        print(json.dumps(dry_payload(inputs), indent=2, sort_keys=True))
        return 0
    if args.command == "run":
        if not args.approved_create_result_dir:
            run_parser.error("explicit --approved-create-result-dir is required")
        result = execute_approved_run()
        print(json.dumps(result, indent=2, sort_keys=True))
        return 0
    raise ValueError("Unknown command")


if __name__ == "__main__":
    raise SystemExit(main())
