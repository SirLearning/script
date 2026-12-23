#!/usr/bin/env python3
"""Extend frozen training-window masks to chr2-5 from verified CP45 v4 exports."""

import argparse
import bisect
import csv
import gzip
import hashlib
import json
import os
import stat
from pathlib import Path

import predictive_training_prepare as legacy
from cp_likelihood_toy import RUN, space
from inventory import sha256
from multichrom_cp_prepare import validate_map
from multiregion_basis import classify

ROOT = legacy.ROOT
EXTEND_ROOT = RUN / "cp/predictive_extend_v1"
FREEZE = legacy.FREEZE
EXPORT = legacy.EXPORT
MAP_PLAN = legacy.MAP_PLAN
KEEP = ROOT / "training45.keep"
V4_PLAN = RUN / "inputs/cp45_execution_plan_v4.json"
V4_PLAN_HASH = "db8913a53bb1cda3164072d591e6b6737a27e1de122ee8739f79fcc3b96fea88"
EXPORT_ROOT = RUN / "inputs/cp45_exports_v1"
PREFLIGHT = RUN / "inputs/cp45_preflight_v1.json"
EXPORTER = (
    Path(__file__).resolve().parents[1]
    / "wheat_finescale_ibd"
    / "cp45_export.py"
)
ANCHOR_ROOT = RUN.parent / "44run_finescale_ibd_pilot/official_sources/csre_qc_v2"
MAP_ROOT = legacy.OLD / "maps"

CHROMS = (
    "chr2A", "chr3A", "chr4A", "chr5A",
    "chr2B", "chr3B", "chr4B", "chr5B",
    "chr2D", "chr3D", "chr4D", "chr5D",
)
BASES = ("lr24", "cl8", "joint16", "lr23_transfer")
VCF_HEADER = (
    "#CHROM", "POS", "ID", "REF", "ALT",
    "QUAL", "FILTER", "INFO", "FORMAT",
)
VALID_GT = ("0/0", "0/1", "1/0", "1/1", "./.")
LIMITS = (
    "Only frozen 45 training IID genotype cells inspected; protected IDs "
    "absent from all derived files. Masks are cohort-specific and source "
    "ascertainment is full-cohort."
)


def _load_frozen_manifest(
    freeze_path=FREEZE,
    export_path=EXPORT,
    keep_path=KEEP,
    map_plan_path=MAP_PLAN,
):
    """Load and validate the frozen training manifests without writing."""
    if sha256(freeze_path) != legacy.FH:
        raise ValueError("Changed freeze manifest")
    if sha256(export_path) != legacy.EH:
        raise ValueError("Changed training export manifest")
    if sha256(map_plan_path) != legacy.MH:
        raise ValueError("Changed map plan")

    freeze = json.loads(Path(freeze_path).read_text())
    export = json.loads(Path(export_path).read_text())
    map_plan = json.loads(Path(map_plan_path).read_text())

    if export.get("keep_sha256") != sha256(keep_path):
        raise ValueError("Changed training45 keep file")
    lines = Path(keep_path).read_text().splitlines()
    if not lines or lines[0] != "#IID":
        raise ValueError("Bad training45 keep header")
    roster = lines[1:]
    permitted = export.get("training_ids_ordered")
    if (
        len(roster) != 45
        or len(set(roster)) != 45
        or not isinstance(permitted, list)
        or len(permitted) != 45
        or len(set(permitted)) != 45
        or roster != permitted
    ):
        raise ValueError("Training roster mismatch")
    protected = set().union(
        *(set(c.get("protected", [])) for c in freeze["cohorts"].values())
    )
    if set(permitted) & protected:
        raise ValueError("Protected ID in training roster")

    for key in BASES:
        cohort = freeze["cohorts"].get(key)
        if cohort is None:
            raise ValueError("Missing frozen cohort")
        if not set(cohort["donors"] + cohort["tune"]) <= set(permitted):
            raise ValueError("Nontraining genotype requested")
        if set(cohort["donors"]) & set(cohort["tune"]):
            raise ValueError("Overlapping donors and tune recipients")

    export_windows = export.get("windows", [])
    if len(export_windows) != 15:
        raise ValueError("Incomplete training window manifest")
    by_chrom = {w["chromosome"]: w for w in export_windows}
    if len(by_chrom) != len(export_windows) or not set(CHROMS) <= set(by_chrom):
        raise ValueError("Missing chr2-5 training windows")
    if set(CHROMS) & set(export.get("prohibited_chromosomes", [])):
        raise ValueError("Prohibited chromosome in chr2-5 windows")
    return freeze, export, map_plan, roster, protected


def _load_v4_plan(
    plan_path=V4_PLAN,
    *,
    freeze_path=FREEZE,
    export_path=EXPORT,
    keep_path=KEEP,
    map_plan_path=MAP_PLAN,
):
    """Validate the frozen v4 paired VCF/BED extraction plan."""
    if sha256(plan_path) != V4_PLAN_HASH:
        raise ValueError("Changed v4 plan")
    plan = json.loads(Path(plan_path).read_text())
    if plan.get("plan_version") != 4:
        raise ValueError("Unsupported plan version")
    if (
        plan.get("vcf_order") != "training_ids_ordered"
        or plan.get("raw_vcf_retained") is not True
        or plan.get("serial") is not True
        or plan.get("execution_order") != ["vcf_export", "source_bed"]
    ):
        raise ValueError("Unsupported v4 plan settings")
    if plan.get("preflight_sha256") != sha256(PREFLIGHT):
        raise ValueError("Changed v4 preflight")
    if plan.get("executor_sha256") != sha256(EXPORTER):
        raise ValueError("Changed v4 executor")
    plink = plan.get("plink")
    if (
        not isinstance(plink, str)
        or not Path(plink).is_file()
        or plan.get("plink_sha256") != sha256(Path(plink))
    ):
        raise ValueError("Changed v4 PLINK")
    expected_outputs = {
        "raw_vcf": "{attempt}/direct.vcf.gz",
        "aligned_vcf": "{attempt}/output.vcf.gz",
        "source_bed": "{attempt}/source_bed.bed",
    }
    if plan.get("outputs") != expected_outputs:
        raise ValueError("Unsupported v4 output layout")
    checks = {
        "keep_sha256": sha256(keep_path),
        "export_sha256": sha256(export_path),
        "panel_freeze_sha256": sha256(freeze_path),
        "map_plan_sha256": sha256(map_plan_path),
    }
    for key, value in checks.items():
        if plan.get(key) != value:
            raise ValueError("v4 plan does not match frozen input")
    if plan.get("cwd") != str(RUN):
        raise ValueError("Wrong v4 plan cwd")
    windows = plan.get("windows", [])
    if len(windows) != 12 or {w["chromosome"] for w in windows} != set(CHROMS):
        raise ValueError("Incomplete v4 window plan")
    for window in windows:
        if window.get("matched_training") != 45:
            raise ValueError("v4 window training sample count mismatch")
        commands = window.get("paired_commands")
        if (
            not isinstance(commands, list)
            or [command.get("kind") for command in commands]
            != ["vcf_export", "source_bed"]
        ):
            raise ValueError("Unsupported v4 paired commands")
    return plan


def _source_snapshot(path):
    info = os.lstat(path)
    if not stat.S_ISREG(info.st_mode):
        raise ValueError("Source is not a regular file")
    return {
        "size": info.st_size,
        "mtime_ns": info.st_mtime_ns,
        "inode": info.st_ino,
        "device": info.st_dev,
    }


def _vcf_sample_order(vcf):
    with gzip.open(vcf, "rt") as handle:
        for line in handle:
            if line.startswith("##"):
                continue
            if line.startswith("#CHROM"):
                return line.rstrip("\n").split("\t")[9:]
            raise ValueError("VCF data before header")
    raise ValueError("Missing VCF header")


def _read_extraction_result(
    chrom,
    plan,
    plan_hash,
    *,
    export_root=EXPORT_ROOT,
    roster=(),
):
    """Return a verified complete v4 extraction for one chromosome only."""
    if chrom not in CHROMS:
        raise ValueError("Only chr2-5 training windows may be extended")
    attempt = Path(export_root) / chrom
    if attempt.is_symlink():
        raise ValueError("Symlinked extraction attempt")
    failed = attempt / "failed.json"
    if failed.exists() or failed.is_symlink():
        raise ValueError("v4 extraction failed or partial result present")
    complete_path = attempt / "complete.json"
    vcf = attempt / "output.vcf.gz"
    raw_vcf = attempt / "direct.vcf.gz"
    bed = attempt / "source_bed.bed"
    bim = attempt / "source_bed.bim"
    fam = attempt / "source_bed.fam"
    if (
        not complete_path.is_file()
        or complete_path.is_symlink()
        or not vcf.is_file()
        or vcf.is_symlink()
    ):
        raise ValueError("Missing verified v4 extraction result")

    complete = json.loads(complete_path.read_text())
    if complete.get("status") != "complete":
        raise ValueError("v4 extraction is not complete")
    if complete.get("cwd") != str(RUN):
        raise ValueError("Wrong extraction cwd")
    if complete.get("samples") != 45:
        raise ValueError("Wrong extraction sample count")
    if complete.get("plan_sha256") != plan_hash:
        raise ValueError("Changed v4 plan")
    if complete.get("vcf_order") != "training_ids_ordered":
        raise ValueError("Wrong final VCF order mode")
    if complete.get("vcf_sha256") != sha256(vcf):
        raise ValueError("Changed extracted VCF")
    if (
        not isinstance(complete.get("markers"), int)
        or isinstance(complete.get("markers"), bool)
        or complete["markers"] <= 0
    ):
        raise ValueError("Wrong extraction marker count")

    ids = list(roster)
    raw_order = complete.get("raw_sample_order")
    final_order = complete.get("sample_order")
    for label, order in (
        ("raw", raw_order),
        ("final", final_order),
    ):
        if (
            not isinstance(order, list)
            or len(order) != 45
            or len(set(order)) != 45
            or set(order) != set(ids)
        ):
            raise ValueError(f"Wrong {label} sample order")
    if final_order != ids:
        raise ValueError("Final sample order is not training_ids_ordered")
    if set(complete.get("source_sha256", {})) != {".pgen", ".pvar", ".psam"}:
        raise ValueError("Incomplete extraction source hashes")

    target = next(w for w in plan["windows"] if w["chromosome"] == chrom)
    source_hashes = {}
    for suffix in (".pgen", ".pvar", ".psam"):
        planned = target["files"][suffix]
        if any(
            key not in planned
            for key in ("path", "size", "mtime_ns", "inode", "device")
        ):
            raise ValueError(f"Missing planned source stat: {suffix}")
        path = Path(planned["path"])
        expected_stat = {
            key: planned[key]
            for key in ("size", "mtime_ns", "inode", "device")
        }
        if _source_snapshot(path) != expected_stat:
            raise ValueError(f"Changed source stat: {suffix}")
        digest = sha256(path)
        if _source_snapshot(path) != expected_stat:
            raise ValueError(f"Source changed while hashing: {suffix}")
        if suffix == ".psam" and "sha256" not in planned:
            raise ValueError("Missing planned PSAM hash")
        if "sha256" in planned and digest != planned["sha256"]:
            raise ValueError(f"Changed source file: {suffix}")
        if complete["source_sha256"].get(suffix) != digest:
            raise ValueError(f"Extraction source hash mismatch: {suffix}")
        source_hashes[suffix] = digest

    psam = Path(target["files"][".psam"]["path"])
    with psam.open(newline="") as handle:
        rows = list(csv.DictReader(handle, delimiter="\t"))
    psam_order = [r["#IID"] for r in rows if r["#IID"] in set(ids)]
    if (
        len(psam_order) != 45
        or len(set(psam_order)) != 45
        or set(psam_order) != set(ids)
        or set(raw_order) != set(psam_order)
    ):
        raise ValueError("Filtered PSAM sample set mismatch")

    if (
        complete.get("raw_vcf") != str(raw_vcf)
        or not raw_vcf.is_file()
        or raw_vcf.is_symlink()
    ):
        raise ValueError("Missing raw VCF evidence")
    if complete.get("raw_vcf_sha256") != sha256(raw_vcf):
        raise ValueError("Changed raw VCF")
    if _vcf_sample_order(raw_vcf) != raw_order:
        raise ValueError("Raw VCF header sample order mismatch")
    if _vcf_sample_order(vcf) != ids:
        raise ValueError("Final VCF header sample order mismatch")

    expected_bed = {".bed": bed, ".bim": bim, ".fam": fam}
    if any(
        complete.get(key) != str(path)
        for key, path in (
            ("source_bed", bed),
            ("source_bim", bim),
            ("source_fam", fam),
        )
    ):
        raise ValueError("Wrong BED evidence path")
    source_bed_hashes = complete.get("source_bed_sha256")
    if (
        not isinstance(source_bed_hashes, dict)
        or set(source_bed_hashes) != set(expected_bed)
    ):
        raise ValueError("Incomplete BED evidence hashes")
    for suffix, path in expected_bed.items():
        if not path.is_file() or path.is_symlink():
            raise ValueError("Missing BED evidence")
        if source_bed_hashes[suffix] != sha256(path):
            raise ValueError("Changed source BED")
    return complete, vcf, ids, source_hashes


def _mask_artifacts(
    chrom,
    vcf,
    map_plan,
    anchors_path,
    mapfile,
    export_window,
    permitted,
    bases,
    *,
    output_dir,
    input_sha256,
    expected_order=None,
    legacy_header=False,
    expected_markers=None,
):
    """Build the original cohort masks in memory, without writing files."""
    pos, cm, window = validate_map(map_plan, chrom, anchors_path, mapfile)
    if window != export_window:
        raise ValueError("Frozen training window and map plan differ")
    if legacy_header:
        if expected_order is not None:
            raise ValueError("Legacy mode takes no expected sample order")
        expected_samples = 129
        expected_columns = 138
    else:
        if expected_order is None:
            raise ValueError("Expected extraction sample order required")
        if (
            len(expected_order) != 45
            or len(set(expected_order)) != 45
            or set(expected_order) != set(permitted)
        ):
            raise ValueError("Wrong expected sample order")
        expected_samples = 45
        expected_columns = 54

    counts = {
        k: dict.fromkeys(
            ("raw", "donor_missing", "donor_het", "donor_monomorphic", "retained"),
            0,
        )
        for k in bases
    }
    seq = {
        k: {i: bytearray() for i in c["donors"] + c["tune"]}
        for k, c in bases.items()
    }
    sites = {k: [] for k in bases}
    cms = {k: [] for k in bases}
    markers = {k: ["chrom\tpos\tid\tref\talt\n"] for k in bases}
    header = None
    last = 0
    raw_total = 0
    with gzip.open(vcf, "rt") as handle:
        for line in handle:
            if line.startswith("#CHROM"):
                if header is not None:
                    raise ValueError("Repeated VCF header")
                cols = line.rstrip("\n").split("\t")
                if tuple(cols[:9]) != VCF_HEADER:
                    raise ValueError("Malformed VCF header")
                names = cols[9:]
                if legacy_header:
                    if (
                        len(names) != expected_samples
                        or len(set(names)) != expected_samples
                        or not set(permitted) <= set(names)
                    ):
                        raise ValueError("Wrong source sample set")
                else:
                    if (
                        len(names) != expected_samples
                        or names != list(expected_order)
                        or len(set(names)) != expected_samples
                    ):
                        raise ValueError("Wrong extracted sample set")
                order = {i: names.index(i) + 9 for i in permitted}
                header = names
            elif line.startswith("#"):
                if last:
                    raise ValueError("Misplaced header")
            else:
                row = line.rstrip("\n").split("\t")
                if (
                    header is None
                    or len(row) != expected_columns
                    or row[0] != chrom
                    or row[8] != "GT"
                    or len(row[3]) != 1
                    or len(row[4]) != 1
                    or row[3] not in ("A", "C", "G", "T")
                    or row[4] not in ("A", "C", "G", "T")
                    or row[3] == row[4]
                ):
                    raise ValueError("Malformed VCF")
                bp = int(row[1])
                if (
                    not window["start_bp"] <= bp <= window["end_bp"]
                    or not pos[0] <= bp <= pos[-1]
                    or bp <= last
                ):
                    raise ValueError("Unsorted/unbracketed site")
                last = bp
                raw_total += 1
                gt = {i: row[order[i]] for i in permitted}
                if any(x not in VALID_GT for x in gt.values()):
                    raise ValueError("Invalid training GT")
                for key, cohort in bases.items():
                    counts[key]["raw"] += 1
                    state = classify([gt[i] for i in cohort["donors"]])
                    counts[key][state] += 1
                    if state != "retained":
                        continue
                    markers[key].append("\t".join(row[:5]) + "\n")
                    sites[key].append(bp)
                    j = min(bisect.bisect_right(pos, bp) - 1, len(pos) - 2)
                    cms[key].append(
                        cm[j]
                        + (cm[j + 1] - cm[j]) * (bp - pos[j]) / (pos[j + 1] - pos[j])
                    )
                    for iid in seq[key]:
                        value = gt[iid]
                        seq[key][iid].append(
                            ord(value[0]) if value in ("0/0", "1/1") else ord("9")
                        )

    if header is None or not last:
        raise ValueError("Empty source")
    if expected_markers is not None and raw_total != expected_markers:
        raise ValueError("Extraction marker count mismatch")

    artifacts = {}
    summary_cohorts = {}
    for key, cohort in bases.items():
        group_sites = sites[key]
        group_cms = cms[key]
        span = group_cms[-1] - group_cms[0] if len(group_cms) > 1 else 0
        gaps = [b - a for a, b in zip(group_sites, group_sites[1:])]
        steps = [b - a for a, b in zip(group_cms, group_cms[1:])]
        gate = (
            len(group_sites) >= 100
            and span >= 2
            and bool(gaps)
            and max(gaps) <= 2000000
            and max(steps) <= 2
            and max(steps) / span <= 0.5
        )
        eligible = {
            i: (
                len(group_sites) > 0
                and (len(group_sites) - seq[key][i].count(57)) / len(group_sites) >= 0.5
            )
            for i in cohort["tune"]
        }
        names = cohort["donors"] + [i for i in cohort["tune"] if eligible[i]]
        if any(57 in seq[key][i] for i in cohort["donors"]):
            raise ValueError("Missing donor genotype")

        produced = [f"{key}.markers.tsv", f"{key}.callability.tsv"]
        artifacts[f"{key}.markers.tsv"] = "".join(markers[key])
        callability = ["sample\tobserved\ttotal\teligible\n"]
        for iid in cohort["tune"]:
            callability.append(
                f"{iid}\t{len(group_sites) - seq[key][iid].count(57)}"
                f"\t{len(group_sites)}\t{str(eligible[iid]).lower()}\n"
            )
        artifacts[f"{key}.callability.tsv"] = "".join(callability)

        if gate:
            produced.extend(
                (f"{key}.phase", f"{key}.ids", f"{key}.rec", f"{key}.donors")
            )
            phase = [
                f"{len(names)}\n",
                f"{len(group_sites)}\n",
                "P " + " ".join(map(str, group_sites)) + "\n",
            ]
            phase.extend(seq[key][iid].decode("ascii") + "\n" for iid in names)
            artifacts[f"{key}.phase"] = "".join(phase)
            artifacts[f"{key}.ids"] = "".join(
                f"{iid}\t{iid}\t1\n" for iid in names
            )
            artifacts[f"{key}.donors"] = "".join(
                f"{iid}\t{'D' if iid in cohort['donors'] else 'R'}\n"
                for iid in names
            )
            rec = ["start.pos recom.rate.perbp\n"]
            for i, bp in enumerate(group_sites):
                rate = (
                    (group_cms[i + 1] - group_cms[i])
                    / (100 * (group_sites[i + 1] - bp))
                    if i + 1 < len(group_sites)
                    else 0
                )
                rec.append(f"{bp}\t{rate:.17g}\n")
            artifacts[f"{key}.rec"] = "".join(rec)

        summary_cohorts[key] = {
            "counts": counts[key],
            "gate_pass": gate,
            "span_cm": span,
            "max_gap_bp": max(gaps, default=None),
            "max_step_cm": max(steps, default=None),
            "tune_total": len(eligible),
            "tune_eligible": sum(eligible.values()),
            "output_sha256": {
                str(Path(output_dir) / name): hashlib.sha256(
                    artifacts[name].encode()
                ).hexdigest()
                for name in produced
            },
        }

    summary = {
        "chromosome": chrom,
        "freeze_sha256": legacy.FH,
        "export_sha256": legacy.EH,
        "input_sha256": input_sha256,
        "cohorts": summary_cohorts,
        "limits": LIMITS,
    }
    return summary, artifacts


def _prepare_chrom(
    chrom,
    *,
    freeze_path=FREEZE,
    export_path=EXPORT,
    keep_path=KEEP,
    map_plan_path=MAP_PLAN,
    plan_path=V4_PLAN,
    export_root=EXPORT_ROOT,
    anchor_root=ANCHOR_ROOT,
    map_root=MAP_ROOT,
    output_root=EXTEND_ROOT,
):
    """Prepare, but do not write, one chr2-5 training-window result."""
    if chrom not in CHROMS:
        raise ValueError("Only chr2-5 training windows may be extended")
    out = Path(output_root) / f"training_{chrom}"
    if out.exists() or out.is_symlink():
        raise FileExistsError("Fresh output directory required")

    freeze, export, map_plan, roster, _ = _load_frozen_manifest(
        freeze_path, export_path, keep_path, map_plan_path
    )
    bases = {key: freeze["cohorts"][key] for key in BASES}
    plan = _load_v4_plan(
        plan_path,
        freeze_path=freeze_path,
        export_path=export_path,
        keep_path=keep_path,
        map_plan_path=map_plan_path,
    )
    plan_hash = sha256(plan_path)
    complete, vcf, order, source_hashes = _read_extraction_result(
        chrom,
        plan,
        plan_hash,
        export_root=export_root,
        roster=roster,
    )
    target_plan = next(w for w in plan["windows"] if w["chromosome"] == chrom)
    target_export = next(w for w in export["windows"] if w["chromosome"] == chrom)
    window = target_export["window"]
    if (
        (target_plan["start_bp"], target_plan["end_bp"])
        != (window["start_bp"], window["end_bp"])
        or target_plan["anchor_sha256"]
        != map_plan["source_anchor_sha256"][chrom]
    ):
        raise ValueError("Frozen window or anchor hash mismatch")
    anchors = Path(anchor_root) / f"{chrom}.anchors.tsv"
    mapfile = Path(map_root) / f"{chrom}.map"
    complete_path = Path(export_root) / chrom / "complete.json"
    input_sha = {
        **{
            str(Path(target_plan["files"][suffix]["path"])): source_hashes[suffix]
            for suffix in (".pgen", ".pvar", ".psam")
        },
        str(vcf): complete["vcf_sha256"],
        str(Path(complete["raw_vcf"])): complete["raw_vcf_sha256"],
        str(Path(complete["source_bed"])): complete["source_bed_sha256"][".bed"],
        str(Path(complete["source_bim"])): complete["source_bed_sha256"][".bim"],
        str(Path(complete["source_fam"])): complete["source_bed_sha256"][".fam"],
        str(anchors): sha256(anchors),
        str(mapfile): sha256(mapfile),
        str(map_plan_path): sha256(map_plan_path),
        str(plan_path): plan_hash,
        str(complete_path): sha256(complete_path),
        str(keep_path): sha256(keep_path),
    }
    summary, artifacts = _mask_artifacts(
        chrom,
        vcf,
        map_plan,
        anchors,
        mapfile,
        window,
        roster,
        bases,
        output_dir=out,
        input_sha256=input_sha,
        expected_order=order,
        expected_markers=complete["markers"],
    )
    return summary, artifacts, out


def _write_outputs(out, artifacts, summary):
    """Write one fresh training directory without replacing existing files."""
    out.mkdir()
    for name, text in artifacts.items():
        with (out / name).open("x", newline="") as handle:
            handle.write(text)
    with (out / "summary.json").open("x") as handle:
        json.dump(summary, handle, indent=2, allow_nan=False)
        handle.write("\n")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--chrom", required=True, choices=CHROMS)
    args = parser.parse_args()
    if Path.cwd().resolve() != RUN.resolve():
        raise ValueError("Wrong cwd")
    space(64 * 1024**2)
    summary, artifacts, out = _prepare_chrom(args.chrom)
    _write_outputs(out, artifacts, summary)
    print(
        json.dumps(
            {
                "chromosome": args.chrom,
                "cohorts": {
                    key: {
                        "sites": value["counts"]["retained"],
                        "gate": value["gate_pass"],
                        "tune_eligible": value["tune_eligible"],
                        "tune_total": value["tune_total"],
                    }
                    for key, value in summary["cohorts"].items()
                },
            }
        )
    )
    if any(not value["gate_pass"] for value in summary["cohorts"].values()):
        raise SystemExit(2)


if __name__ == "__main__":
    main()
