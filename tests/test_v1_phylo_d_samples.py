from __future__ import annotations

import copy
import csv
import json
from collections import Counter
from pathlib import Path
from typing import Any

import pytest

from scripts import v1_phylo_d_samples as d

L1_FINE = (
    ("D_1001", "L1"),
    ("D_1002", "L1E"),
    ("D_1003", "L1EX"),
    ("D_1004", "L1EY"),
    ("D_1005", "L1W"),
)
L2_FINE = (
    ("D_2001", "L2"),
    ("D_2002", "L2E"),
    ("D_2003", "L2W"),
)
L1_IDS = tuple(sorted(name for name, _ in L1_FINE))
L2_IDS = tuple(sorted(name for name, _ in L2_FINE))
L3_ID = "D_3001"
MIXED_IDS = tuple(d.MIXED_INGROUP_IDS)
NEW_DOWNLOAD_IDS = tuple(sorted(d.NEW_DOWNLOAD_TOKENS))
D_ARM_EXTRAS = ("ABD_0042", "ABD_9003", "CS_mp_2018_8X")


def small_expected() -> dict[str, Any]:
    return {
        "core": 2,
        "dd_total": 50,
        "dd_classes": {"L1": 5, "L2": 40, "L3": 1, "L1/L2": 4},
        "dd_ingroup": 45,
        "dd_outgroup": 5,
        "ingroup": 47,
        "outgroup": 5,
        "tree": 52,
        "new_download": 37,
    }


def _attributes(
    ploidy_group: str,
    *,
    lineage: str | None = None,
    evolution: str = "",
) -> dict[str, Any]:
    values = [
        {
            "attribute_name": "ploidy_classified",
            "value": {
                "AABBDD": "hexaploid",
                "AABB": "tetraploid",
                "DD": "diploid",
            }.get(ploidy_group, "unknown"),
        },
        {"attribute_name": "evolution_classified", "value": evolution},
    ]
    if lineage is not None:
        values.append({"attribute_name": "ddLineage", "value": lineage})
    return {"attribute_values": values}


def _record(
    name: str,
    ploidy_group: str,
    *,
    lineage: str | None = None,
    evolution: str = "",
    population: str = "VMap3",
    bams: list[str] | None = None,
    bam_count: int | None = None,
) -> dict[str, Any]:
    bams = [name] if bams is None else bams
    return {
        "merged_taxon": name,
        "population": population,
        "ploidy_group": ploidy_group,
        "source_taxa": [name],
        "bams": bams,
        "bam_count": len(bams) if bam_count is None else bam_count,
        "germplasm": _attributes(ploidy_group, lineage=lineage, evolution=evolution),
    }


def _dataset() -> tuple[list[dict[str, Any]], dict[str, float], list[str]]:
    records = [
        _record("ABD_9001", "AABBDD", population="VMap4"),
        _record("ABD_9002", "AABBDD", population="VMap4"),
    ]
    coverage = {"ABD_9001": 2.0, "ABD_9002": 2.0}
    core_ids = ["ABD_9001", "ABD_9002"]

    excluded = [
        _record("ABD_9003", "AABBDD", population="VMap4"),
        _record("CS_mp_2018_8X", "AABBDD", population="VMap4"),
        _record("ABD_0042", "AABB"),
        _record("AB_9001", "AABB"),
    ]
    records.extend(excluded)
    coverage.update(
        {
            "ABD_9003": 0.5,
            "CS_mp_2018_8X": 5.0,
            "ABD_0042": 5.0,
            "AB_9001": 10.0,
        }
    )

    for name, fine in L1_FINE:
        records.append(
            _record(name, "DD", lineage=fine, evolution="tauschii (L1/L3)")
        )
        coverage[name] = 4.0
    for name, fine in L2_FINE:
        records.append(
            _record(name, "DD", lineage=fine, evolution="strangulata (L2)")
        )
        coverage[name] = 8.0
    records.append(_record("D_3001", "DD", lineage="L3", evolution="tauschii (L1/L3)"))
    coverage["D_3001"] = 6.0
    for name in MIXED_IDS:
        records.append(
            _record(name, "DD", lineage="L1/L2", evolution="tauschii (L1/L3)")
        )
        coverage[name] = 9.0
    for index, name in enumerate(NEW_DOWNLOAD_IDS):
        fine = "L2E" if index % 2 == 0 else "L2W"
        records.append(
            _record(name, "DD", lineage=fine, evolution="strangulata (L2)")
        )
        coverage[name] = 11.0 + index / 100.0
    return records, coverage, core_ids


def _set_attribute(record: dict[str, Any], attribute: str, value: str) -> None:
    for item in record["germplasm"]["attribute_values"]:
        if item["attribute_name"] == attribute:
            item["value"] = value
            return
    record["germplasm"]["attribute_values"].append(
        {"attribute_name": attribute, "value": value}
    )


def _write_run_fixture(tmp_path: Path) -> dict[str, Any]:
    records, coverage, core_ids = _dataset()
    input_dir = tmp_path / "inputs"
    input_dir.mkdir()
    taxa_map = input_dir / "taxaBamMap.tsv"
    taxa_lines = ["Taxa\tCoverage-Of-All-Bams\tBams"]
    for record in records:
        name = record["merged_taxon"]
        taxa_lines.append(f"{name}\t{coverage[name]}\t{name}")
    taxa_map.write_text("\n".join(taxa_lines) + "\n", encoding="utf-8")
    germplasm = input_dir / "germplasm.json"
    germplasm.write_text(
        json.dumps({"count": len(records), "germplasms": records}, indent=2) + "\n",
        encoding="utf-8",
    )

    run_dir = tmp_path / "58run_v1_phylo"
    samples = run_dir / "samples"
    samples.mkdir(parents=True)
    old_files = {
        "A.core.txt": "A_9001\n",
        "B.core.txt": "B_9001\n",
        "D.core.txt": "\n".join(core_ids) + "\n",
        "D.outgroup.txt": "OLD_D_OUTGROUP\n",
        "D.tree.txt": "OLD_D_TREE\n",
    }
    for name, content in old_files.items():
        (samples / name).write_text(content, encoding="utf-8")
    sums = "".join(
        f"{d.v1_samples.sha256_file(samples / name)}  {name}\n"
        for name in sorted(old_files)
    )
    (samples / "SHA256SUMS").write_text(sums, encoding="utf-8")
    old_hashes = {
        entry.name: d.v1_samples.sha256_file(entry) for entry in samples.iterdir()
    }

    tree_ids = _tree_ids(core_ids)
    d_arm_ids = _d_arm_ids(core_ids)
    main_v1 = tmp_path / "main_v1"
    _write_psams(main_v1, d_arm_ids)
    return {
        "run_dir": run_dir,
        "samples": samples,
        "taxa_map": taxa_map,
        "germplasm": germplasm,
        "main_v1": main_v1,
        "records": records,
        "coverage": coverage,
        "core_ids": core_ids,
        "tree_ids": tree_ids,
        "d_arm_ids": d_arm_ids,
        "expected": small_expected(),
        "old_hashes": old_hashes,
    }


def _tree_ids(core_ids: list[str]) -> list[str]:
    ingroup = set(core_ids) | set(L2_IDS) | set(NEW_DOWNLOAD_IDS) | {L3_ID} | set(MIXED_IDS)
    return sorted(ingroup | set(L1_IDS))


def _d_arm_ids(core_ids: list[str]) -> list[str]:
    return sorted(set(_tree_ids(core_ids)) | set(D_ARM_EXTRAS))


def _write_psams(
    main_v1: Path,
    arm_ids: list[str],
    *,
    missing_arm: int | None = None,
    missing_id: str | None = None,
    duplicate_arm: int | None = None,
) -> None:
    main_v1.mkdir()
    for arm_number in d.D_ARM_NUMBERS:
        ids = list(arm_ids)
        if arm_number == missing_arm and missing_id is not None:
            ids.remove(missing_id)
        if arm_number == duplicate_arm:
            ids.append(ids[0])
        rows = ["#IID\tSEX"] + [f"{name}\tNA" for name in ids]
        (main_v1 / f"chr{arm_number:03d}.plink2.psam").write_text(
            "\n".join(rows) + "\n", encoding="utf-8"
        )


def test_expected_constants_and_corrected_ids() -> None:
    assert d.EXPECTED_D == {
        "core": 5036,
        "dd_total": 598,
        "dd_classes": {"L1": 359, "L2": 234, "L3": 1, "L1/L2": 4},
        "dd_ingroup": 239,
        "dd_outgroup": 359,
        "ingroup": 5275,
        "outgroup": 359,
        "tree": 5634,
        "new_download": 37,
    }
    assert tuple(d.MIXED_INGROUP_IDS) == (
        "D_0341",
        "D_0368",
        "D_0394",
        "D_0549",
    )
    assert len(NEW_DOWNLOAD_IDS) == 37


def test_build_d_selection_groups_tree_layers_and_audits_dd(tmp_path: Path) -> None:
    fixture = _write_run_fixture(tmp_path)
    selection = d.build_d_selection(
        fixture["records"],
        fixture["coverage"],
        fixture["core_ids"],
        expected=fixture["expected"],
    )
    expected_ingroup = sorted(
        set(fixture["core_ids"])
        | set(L2_IDS)
        | set(NEW_DOWNLOAD_IDS)
        | {L3_ID}
        | set(MIXED_IDS)
    )
    assert selection.lists["ingroup"] == expected_ingroup
    assert selection.lists["outgroup"] == sorted(L1_IDS)
    assert selection.lists["tree"] == fixture["tree_ids"]
    assert selection.d_arm_ids == tuple(fixture["d_arm_ids"])
    assert selection.summary == fixture["expected"]
    assert selection.mixed_ids == MIXED_IDS
    assert selection.new_download_ids == NEW_DOWNLOAD_IDS
    assert all(
        selection.checks[key]
        for key in (
            "core_matches_kept_hexaploids",
            "dd_all_bams_consistent",
            "dd_all_depth_ge_min",
            "dd_accounted",
            "mixed_ids_match_expected",
            "mixed_all_in_ingroup",
            "new_download_all_l2",
            "new_download_all_in_ingroup",
            "d_arm_universe_contains_tree",
            "tree_equals_ingroup_plus_outgroup",
            "expected_counts_verified",
        )
    )
    assert selection.checks["core_dd_overlap"] == 0
    assert selection.checks["output_duplicate_ids"] == 0
    assert selection.checks["ingroup_outgroup_overlap"] == 0

    assert len(selection.audit_rows) == 50
    groups = Counter(row["group"] for row in selection.audit_rows)
    assert groups == {"ingroup": 45, "outgroup": 5}
    new_download_rows = [row for row in selection.audit_rows if row["new_download"] == "yes"]
    assert [row["merged_taxon"] for row in new_download_rows] == list(NEW_DOWNLOAD_IDS)
    assert all(row["group"] == "ingroup" for row in new_download_rows)
    mixed_rows = [row for row in selection.audit_rows if row["ddLineage"] == "L1/L2"]
    assert {row["merged_taxon"] for row in mixed_rows} == set(MIXED_IDS)
    assert all(row["group"] == "ingroup" for row in mixed_rows)


def test_build_d_selection_rejects_bad_core_bam_and_lineage(tmp_path: Path) -> None:
    fixture = _write_run_fixture(tmp_path)
    records = fixture["records"]
    coverage = fixture["coverage"]

    with pytest.raises(ValueError, match="does not equal the kept hexaploid"):
        d.build_d_selection(
            records,
            coverage,
            fixture["core_ids"][:1],
            expected=fixture["expected"],
        )

    bad_bam = copy.deepcopy(records)
    bam_record = next(record for record in bad_bam if record["merged_taxon"] == "D_1001")
    bam_record["bam_count"] = 2
    with pytest.raises(ValueError, match="bam_count"):
        d.build_d_selection(
            bad_bam,
            coverage,
            fixture["core_ids"],
            expected=fixture["expected"],
        )

    bad_lineage = copy.deepcopy(records)
    lineage_record = next(
        record for record in bad_lineage if record["merged_taxon"] == "D_1001"
    )
    _set_attribute(lineage_record, "ddLineage", "L9")
    with pytest.raises(ValueError, match="unknown merged ddLineage"):
        d.build_d_selection(
            bad_lineage,
            coverage,
            fixture["core_ids"],
            expected=fixture["expected"],
        )


def test_existing_sample_sha_verification_refuses_a_mismatch(tmp_path: Path) -> None:
    fixture = _write_run_fixture(tmp_path)
    existing = d.verify_existing_samples(fixture["samples"])
    assert existing.core_ids == tuple(fixture["core_ids"])
    assert existing.extra_files == ()
    assert existing.files["D.core.txt"] == fixture["old_hashes"]["D.core.txt"]

    (fixture["samples"] / "A.core.txt").write_text("tampered\n", encoding="utf-8")
    with pytest.raises(ValueError, match="SHA mismatch"):
        d.verify_existing_samples(fixture["samples"])


def test_d_arms_require_all_tree_ids_and_unique_iids(tmp_path: Path) -> None:
    fixture = _write_run_fixture(tmp_path)
    arms = d.verify_d_arms(
        fixture["main_v1"], fixture["tree_ids"], fixture["d_arm_ids"]
    )
    assert len(arms) == 14
    assert {arm["arm"] for arm in arms} == set(d.D_ARM_NUMBERS)
    assert all(arm["rows"] == 55 for arm in arms)
    assert all(arm["unique_iids"] == 55 for arm in arms)
    assert all(arm["missing_expected"] == 0 for arm in arms)
    assert all(arm["extra_outside_expected"] == 0 for arm in arms)
    assert all(arm["missing_tree"] == 0 for arm in arms)
    assert all(arm["extra_beyond_tree"] == 3 for arm in arms)

    missing_main = tmp_path / "missing_main"
    _write_psams(
        missing_main,
        fixture["d_arm_ids"],
        missing_arm=5,
        missing_id=NEW_DOWNLOAD_IDS[0],
    )
    with pytest.raises(ValueError, match="D-arm ID set differs"):
        d.verify_d_arms(
            missing_main, fixture["tree_ids"], fixture["d_arm_ids"]
        )

    duplicate_main = tmp_path / "duplicate_main"
    _write_psams(duplicate_main, fixture["d_arm_ids"], duplicate_arm=5)
    with pytest.raises(ValueError, match="duplicate IID"):
        d.verify_d_arms(
            duplicate_main, fixture["tree_ids"], fixture["d_arm_ids"]
        )


def test_cli_dry_run_formal_write_and_overwrite_refusal(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch, capsys: pytest.CaptureFixture[str]
) -> None:
    fixture = _write_run_fixture(tmp_path)
    monkeypatch.setattr(d, "EXPECTED_D", fixture["expected"])
    args = [
        "--run-dir",
        str(fixture["run_dir"]),
        "--taxa-map",
        str(fixture["taxa_map"]),
        "--germplasm",
        str(fixture["germplasm"]),
        "--main-v1",
        str(fixture["main_v1"]),
    ]
    target = fixture["run_dir"] / "D_L1" / "samples"
    output_names = {
        "D.ingroup.txt",
        "D.outgroup.txt",
        "D.tree.txt",
        "DD_grouping_audit.tsv",
        "manifest.json",
    }

    assert d.main(args + ["--dry-run"]) == 0
    report = json.loads(capsys.readouterr().out)
    assert report["status"] == "dry_run_ok"
    assert report["counts"] == fixture["expected"]
    assert set(report["outputs"]) == output_names
    dry_outputs = {
        name: values["sha256"] for name, values in report["outputs"].items()
    }
    assert not (fixture["run_dir"] / "D_L1").exists()
    assert {
        entry.name: d.v1_samples.sha256_file(entry)
        for entry in fixture["samples"].iterdir()
    } == fixture["old_hashes"]

    assert d.main(args) == 0
    report = json.loads(capsys.readouterr().out)
    assert report["status"] == "written"
    assert {
        name: values["sha256"] for name, values in report["outputs"].items()
    } == dry_outputs
    assert target.is_dir()
    assert {entry.name for entry in target.iterdir()} == output_names
    assert {
        entry.name: d.v1_samples.sha256_file(entry)
        for entry in fixture["samples"].iterdir()
    } == fixture["old_hashes"]

    ingroup = (target / "D.ingroup.txt").read_text(encoding="utf-8").splitlines()
    outgroup = (target / "D.outgroup.txt").read_text(encoding="utf-8").splitlines()
    tree = (target / "D.tree.txt").read_text(encoding="utf-8").splitlines()
    assert ingroup == sorted(ingroup)
    assert outgroup == list(L1_IDS)
    assert tree == fixture["tree_ids"]
    assert set(d.MIXED_INGROUP_IDS) <= set(ingroup)
    assert set(NEW_DOWNLOAD_IDS) <= set(ingroup)
    assert "OLD_D_OUTGROUP" not in outgroup

    audit_text = (target / "DD_grouping_audit.tsv").read_text(encoding="utf-8")
    reader = csv.DictReader(audit_text.splitlines(), delimiter="\t")
    rows = list(reader)
    assert tuple(reader.fieldnames or ()) == d.AUDIT_COLUMNS
    assert len(rows) == 50
    assert sum(row["new_download"] == "yes" for row in rows) == 37

    manifest = json.loads((target / "manifest.json").read_text(encoding="utf-8"))
    assert manifest["schema"] == "v1_phylo_d_samples.v1"
    assert manifest["counts"] == fixture["expected"]
    assert manifest["output_dir"] == str(target)
    assert manifest["d_arms"]["expected_ids"] == len(fixture["d_arm_ids"])
    assert manifest["d_arms"]["all_expected_present"] is True
    assert manifest["files"] == {
        name: d.v1_samples.sha256_file(target / name)
        for name in (
            "D.ingroup.txt",
            "D.outgroup.txt",
            "D.tree.txt",
            "DD_grouping_audit.tsv",
        )
    }
    assert manifest["existing_samples"]["stale_D_files_verified_not_used"] == [
        "D.outgroup.txt",
        "D.tree.txt",
    ]

    before_refusal = {
        entry.name: d.v1_samples.sha256_file(entry) for entry in target.iterdir()
    }
    assert d.main(args) == 2
    captured = capsys.readouterr()
    assert "refusing to overwrite" in captured.err
    assert {
        entry.name: d.v1_samples.sha256_file(entry) for entry in target.iterdir()
    } == before_refusal
