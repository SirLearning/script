"""V1_phylo all-sample panels from actual main_v1 psams."""

from __future__ import annotations

import copy
import hashlib
import json
from dataclasses import replace
from pathlib import Path
from typing import Any

import pytest

from scripts import v1_phylo_all_samples as a
from scripts import v1_phylo_d_samples as d
from scripts import v1_phylo_samples as s

MIXED = tuple(d.MIXED_INGROUP_IDS)
EXPLICIT_IDS = tuple(s.EXPLICIT_EXCLUSIONS)
ALL_IDS = (
    "ABD_9002",
    "ABD_9001",
    "AB_9001",
    "DE_9002",
    "A_9001",
    "A_9002",
    "A_9003",
    "S_9001",
    "D_1001",
    "D_1002",
    "D_2001",
    "D_0084",
    *MIXED,
    "ABD_9003",
    s.EXCLUDED_SAMPLE,
    *s.AABBDD_LIBRARY_WRONG_PLOIDY,
    *s.AABB_LIBRARY_WRONG_PLOIDY,
)
KEPT_IDS = ALL_IDS[:16]
A_PANEL = (
    "ABD_9002",
    "ABD_9001",
    "AB_9001",
    "DE_9002",
    "A_9001",
    "A_9002",
    "A_9003",
)
B_PANEL = ("ABD_9002", "ABD_9001", "AB_9001", "DE_9002", "S_9001")
D_PANEL = (
    "ABD_9002",
    "ABD_9001",
    "D_1001",
    "D_1002",
    "D_2001",
    "D_0084",
    *MIXED,
)

SMALL_EXPECTED: dict[str, Any] = {
    "input": 36,
    "kept": 16,
    "excluded_total": 20,
    "panels": {"A": 7, "B": 5, "D": 10, "Others": 16},
    "trees": {"A": 7, "B": 5, "D": 10},
    "ingroup": {"A": 5, "B": 4, "D": 8},
    "outgroup": {"A": 2, "B": 1, "D": 2},
    "arms": {
        "A": {"input": 27, "kept": 7, "excluded": 20},
        "B": {"input": 25, "kept": 5, "excluded": 20},
        "D": {"input": 25, "kept": 10, "excluded": 15},
        "Others": {"input": 36, "kept": 16, "excluded": 20},
    },
    "source_libraries": {
        "AABBDD": {"total": 17, "kept": 2, "excluded": 15},
        "AABB": {"total": 7, "kept": 2, "excluded": 5},
        "outgroup_A": {"total": 3, "kept": 3, "excluded": 0},
        "outgroup_B": {"total": 1, "kept": 1, "excluded": 0},
        "outgroup_D": {"total": 8, "kept": 8, "excluded": 0},
    },
    "ploidy_groups": {
        "AABBDD": {"total": 4, "kept": 2, "excluded": 2},
        "AABB": {"total": 15, "kept": 2, "excluded": 13},
        "AA": {"total": 8, "kept": 3, "excluded": 5},
        "SS": {"total": 1, "kept": 1, "excluded": 0},
        "DD": {"total": 8, "kept": 8, "excluded": 0},
    },
    "diploid": {"total": 17, "kept": 12, "excluded": 5},
    "dd": {
        "total": 8,
        "classes": {"L1": 2, "L2": 1, "L3": 1, "L1/L2": 4},
        "ingroup": 6,
        "outgroup": 2,
    },
    "urartu_in_ingroup": 1,
    "reasons": {"wrong_ploidy": 18, "low_depth": 1, "excluded_sample": 1},
    "excluded_sources": {
        "AABBDD": 15,
        "AABB": 5,
        "outgroup_A": 0,
        "outgroup_B": 0,
        "outgroup_D": 0,
    },
}

EXPECTED_FILES = {
    "A.panel.txt",
    "B.panel.txt",
    "D.panel.txt",
    "Others.panel.txt",
    "A.tree.txt",
    "A.ingroup.txt",
    "A.outgroup.txt",
    "B.tree.txt",
    "B.ingroup.txt",
    "B.outgroup.txt",
    "D.tree.txt",
    "D.ingroup.txt",
    "D.outgroup.txt",
    "all_samples.tsv",
    "excluded.tsv",
    "manifest.json",
    "SHA256SUMS",
}


def _attributes(
    ploidy_group: str, *, lineage: str | None = None, evolution: str = ""
) -> dict[str, Any]:
    values = [
        {
            "attribute_name": "ploidy_classified",
            "value": {
                "AABBDD": "hexaploid",
                "AABB": "tetraploid",
                "AA": "diploid",
                "SS": "diploid",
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
) -> dict[str, Any]:
    bams = [name]
    return {
        "merged_taxon": name,
        "population": population,
        "ploidy_group": ploidy_group,
        "source_taxa": [name],
        "bams": bams,
        "bam_count": len(bams),
        "germplasm": _attributes(
            ploidy_group, lineage=lineage, evolution=evolution
        ),
    }


def small_fixture() -> dict[str, Any]:
    records: list[dict[str, Any]] = []
    coverage: dict[str, float] = {}

    def add(
        name: str,
        ploidy: str,
        *,
        lineage: str | None = None,
        evolution: str = "",
        depth: float = 2.0,
        population: str = "VMap3",
    ) -> None:
        records.append(
            _record(
                name,
                ploidy,
                lineage=lineage,
                evolution=evolution,
                population=population,
            )
        )
        coverage[name] = depth

    add("ABD_9002", "AABBDD", evolution="Cultivar")
    add("ABD_9001", "AABBDD", evolution="Cultivar")
    add("AB_9001", "AABB", evolution="Durum")
    add("DE_9002", "AABB", evolution="Domesticated emmer")
    add("A_9001", "AA", evolution="wild einkorn")
    add("A_9002", "AA", evolution="domesticated einkorn")
    add("A_9003", "AA", evolution="urartu")
    add("S_9001", "SS", evolution="speltoides")
    add("D_1001", "DD", lineage="L1", evolution="tauschii (L1/L3)")
    add("D_1002", "DD", lineage="L1E", evolution="tauschii (L1/L3)")
    add("D_2001", "DD", lineage="L2", evolution="strangulata (L2)")
    add("D_0084", "DD", lineage="L3", evolution="tauschii (L1/L3)")
    for name in MIXED:
        add(name, "DD", lineage="L1/L2", evolution="tauschii (L1/L3)")
    add("ABD_9003", "AABBDD", evolution="Cultivar", depth=0.5)
    add(s.EXCLUDED_SAMPLE, "AABBDD", evolution="Cultivar", depth=5.0)
    for name in s.AABBDD_LIBRARY_WRONG_PLOIDY:
        add(name, "AABB", evolution="corrected AABB")
    for name in s.AABB_LIBRARY_WRONG_PLOIDY:
        add(name, "AA", evolution="corrected AA")

    libraries = {
        record["merged_taxon"]: s.library_of(s._sample_from_record(record, coverage))
        for record in records
    }
    groups = {
        "A": [
            name
            for name in ALL_IDS
            if libraries[name] in ("AABBDD", "AABB", "outgroup_A")
        ],
        "B": [
            name
            for name in ALL_IDS
            if libraries[name] in ("AABBDD", "AABB", "outgroup_B")
        ],
        "D": [
            name
            for name in ALL_IDS
            if libraries[name] in ("AABBDD", "outgroup_D")
        ],
        "Others": list(ALL_IDS),
    }
    assert len(records) == 36
    assert {name for name in coverage} == set(ALL_IDS)
    assert [len(groups[group]) for group in a.PANEL_NAMES] == [27, 25, 25, 36]
    return {
        "records": records,
        "coverage": coverage,
        "groups": groups,
        "all_ids": list(ALL_IDS),
        "expected": SMALL_EXPECTED,
    }


def _write_psams(
    main_v1: Path,
    data: dict[str, Any],
    *,
    overrides: dict[int, tuple[str, ...]] | None = None,
    omit: tuple[int, ...] = (),
    extra: str | None = None,
) -> None:
    main_v1.mkdir(parents=True, exist_ok=True)
    for group in a.PANEL_NAMES:
        for arm in a.ARM_NUMBERS_BY_PANEL[group]:
            if arm in omit:
                continue
            ids = (overrides or {}).get(arm, tuple(data["groups"][group]))
            rows = ["#IID\tSEX"] + [f"{name}\tNA" for name in ids]
            (main_v1 / f"chr{arm:03d}.plink2.psam").write_text(
                "\n".join(rows) + "\n", encoding="utf-8"
            )
    if extra is not None:
        (main_v1 / extra).write_text("#IID\tSEX\n", encoding="utf-8")


def _write_inputs(
    root: Path,
    data: dict[str, Any],
    *,
    overrides: dict[int, tuple[str, ...]] | None = None,
    omit: tuple[int, ...] = (),
    extra: str | None = None,
) -> dict[str, Path]:
    root.mkdir(parents=True, exist_ok=True)
    main_v1 = root / "main_v1"
    _write_psams(main_v1, data, overrides=overrides, omit=omit, extra=extra)
    taxa_map = root / "final.ALL.taxaBamMap.txt"
    lines = ["Taxa\tCoverage-Of-All-Bams\tBams"]
    for name in sorted(data["coverage"]):
        lines.append(f"{name}\t{data['coverage'][name]:g}\t{name}")
    taxa_map.write_text("\n".join(lines) + "\n", encoding="utf-8")
    germplasm = root / "anno.json"
    payload = {
        "germplasms": sorted(
            data["records"], key=lambda record: record["merged_taxon"]
        ),
        "count": len(data["records"]),
    }
    germplasm.write_text(
        json.dumps(payload, indent=2, sort_keys=True) + "\n", encoding="utf-8"
    )
    return {
        "main_v1": main_v1,
        "taxa_map": taxa_map,
        "germplasm": germplasm,
    }


@pytest.fixture()
def dataset(tmp_path: Path) -> dict[str, Any]:
    data = small_fixture()
    paths = _write_inputs(tmp_path, data)
    arms = a.load_psam_arms(paths["main_v1"])
    return {**data, **paths, "arms": arms}


def test_constants_and_policies() -> None:
    assert a.ALL_ARM_NUMBERS == tuple(range(45))
    assert a.A_ARM_NUMBERS == (
        1,
        2,
        7,
        8,
        13,
        14,
        19,
        20,
        25,
        26,
        31,
        32,
        37,
        38,
    )
    assert a.B_ARM_NUMBERS == (
        3,
        4,
        9,
        10,
        15,
        16,
        21,
        22,
        27,
        28,
        33,
        34,
        39,
        40,
    )
    assert a.D_ARM_NUMBERS == (
        5,
        6,
        11,
        12,
        17,
        18,
        23,
        24,
        29,
        30,
        35,
        36,
        41,
        42,
    )
    assert a.OTHER_ARM_NUMBERS == (0, 43, 44)
    assert len(s.AABBDD_LIBRARY_WRONG_PLOIDY) == 13
    assert len(s.AABB_LIBRARY_WRONG_PLOIDY) == 5
    assert a.EXPECTED_ALL["input"] == 6211
    assert a.EXPECTED_ALL["kept"] == 6156
    assert a.EXPECTED_ALL["excluded_total"] == 55
    assert a.EXPECTED_ALL["panels"] == {
        "A": 5548,
        "B": 5467,
        "D": 5634,
        "Others": 6156,
    }
    assert a.EXPECTED_ALL["ingroup"] == {"A": 5488, "B": 5457, "D": 5275}
    assert a.EXPECTED_ALL["outgroup"] == {"A": 60, "B": 10, "D": 359}
    assert a.EXPECTED_ALL["reasons"] == {
        "wrong_ploidy": 18,
        "low_depth": 36,
        "excluded_sample": 1,
    }
    assert a.EXPECTED_ALL["urartu_in_ingroup"] == 31
    assert a.D_SPECIAL_INGROUP_IDS == ("D_0084",)
    assert a.ROOTING_POLICY["A"]["ingroup"].endswith("31 urartu records")
    assert "D_0084" in a.ROOTING_POLICY["D"]["ingroup"]
    assert a.SITE_POLICY["mac_filter"]["minimum"] == 5
    assert "outgroups included" in a.SITE_POLICY["sample_scope"]
    assert a.SITE_POLICY["indels"] == "removed"
    assert a.SITE_POLICY["extra_filters"].startswith("no additional MAF")
    assert a.SITE_POLICY["old_info"] == "not used"
    assert a.FASTA_POLICY["min_non_N_fraction"] == 0.5
    assert a.FASTA_POLICY["missing_or_heterozygous"] == "N"
    assert a.FASTA_POLICY["alleles"] == "both REF and ALT observed as homozygotes"
    assert a.DOWNSTREAM_LAYOUT["pfile"]["dir"] == "v1_phylo"
    assert a.DOWNSTREAM_LAYOUT["fasta"]["dir"] == "fourdtv"
    assert a.DOWNSTREAM_LAYOUT["trees"]["dir"] == "trees"


def test_load_psam_arms_uses_actual_ids_and_order(dataset: dict[str, Any]) -> None:
    arms = a.load_psam_arms(dataset["main_v1"])
    assert len(arms) == 45
    counts = {group: 0 for group in a.PANEL_NAMES}
    for item in arms:
        counts[item.group] += 1
        assert item.iids == tuple(dataset["groups"][item.group])
        assert item.sha256 == s.sha256_file(item.path)
    assert counts == {"A": 14, "B": 14, "D": 14, "Others": 3}
    assert len({item.iids for item in arms}) == 4


def test_load_psam_arms_rejects_missing_extra_order_and_duplicate(
    tmp_path: Path,
) -> None:
    data = small_fixture()
    missing = _write_inputs(tmp_path / "missing", data, omit=(1,))
    with pytest.raises(ValueError, match="main_v1 psam layout differs"):
        a.load_psam_arms(missing["main_v1"])

    extra = _write_inputs(
        tmp_path / "extra", data, extra="chr045.plink2.psam"
    )
    with pytest.raises(ValueError, match="main_v1 psam layout differs"):
        a.load_psam_arms(extra["main_v1"])

    a_ids = tuple(data["groups"]["A"])
    order = _write_inputs(
        tmp_path / "order",
        data,
        overrides={1: (a_ids[-1], *a_ids[:-1])},
    )
    with pytest.raises(ValueError, match="A arms are not identical"):
        a.load_psam_arms(order["main_v1"])

    duplicate_ids = (*a_ids, a_ids[0])
    duplicate = _write_inputs(
        tmp_path / "duplicate", data, overrides={1: duplicate_ids}
    )
    with pytest.raises(ValueError, match="duplicate IID"):
        a.load_psam_arms(duplicate["main_v1"])


def test_build_selection_corrected_panels_roles_and_audit(
    dataset: dict[str, Any],
) -> None:
    selection = a.build_selection(
        dataset["records"],
        dataset["coverage"],
        dataset["arms"],
        expected=dataset["expected"],
    )
    assert selection.summary == SMALL_EXPECTED
    assert selection.panels == {
        "A": A_PANEL,
        "B": B_PANEL,
        "D": D_PANEL,
        "Others": KEPT_IDS,
    }
    assert selection.tree == {"A": A_PANEL, "B": B_PANEL, "D": D_PANEL}
    assert selection.ingroup == {
        "A": ("ABD_9002", "ABD_9001", "AB_9001", "DE_9002", "A_9003"),
        "B": ("ABD_9002", "ABD_9001", "AB_9001", "DE_9002"),
        "D": ("ABD_9002", "ABD_9001", "D_2001", "D_0084", *MIXED),
    }
    assert selection.outgroup == {
        "A": ("A_9001", "A_9002"),
        "B": ("S_9001",),
        "D": ("D_1001", "D_1002"),
    }
    assert selection.checks["expected_counts_verified"] is True
    assert selection.checks["tree_equals_panel"] is True
    assert selection.checks["no_hidden_removals"] is True
    assert selection.checks["partial_missing"] == {
        library: 0 for library in a.LIBRARY_ORDER
    }
    assert selection.checks["non_dd_aa_partial_missing"] == 0
    assert selection.checks["psam_arm_groups"] == {
        "A": 14,
        "B": 14,
        "D": 14,
        "Others": 3,
    }
    assert selection.source_library["ABD_0042"] == "AABBDD"
    assert selection.source_library["AB_0043"] == "AABB"
    assert selection.source_library["ABD_9001"] == "AABBDD"
    assert selection.source_library["AB_9001"] == "AABB"
    assert selection.dd_family["D_0084"] == "L3"
    assert selection.dd_lineage["D_0084"] == "L3"
    assert selection.dd_family["D_1001"] == "L1"
    assert selection.dd_family[MIXED[0]] == "L1/L2"

    rows = {row["sample"]: row for row in selection.all_rows}
    assert [row["sample"] for row in selection.all_rows] == list(ALL_IDS)
    assert rows["ABD_9002"]["status"] == "kept"
    assert rows["ABD_9002"]["A_role"] == "ingroup"
    assert rows["ABD_9002"]["B_role"] == "ingroup"
    assert rows["ABD_9002"]["D_role"] == "ingroup"
    assert rows["ABD_9002"]["Others_role"] == "panel"
    assert rows["AB_9001"]["A_role"] == "ingroup"
    assert rows["AB_9001"]["D_role"] == ""
    assert rows["A_9001"]["A_role"] == "outgroup"
    assert rows["A_9003"]["A_role"] == "ingroup"
    assert rows["S_9001"]["B_role"] == "outgroup"
    assert rows["D_1001"]["D_role"] == "outgroup"
    assert rows["D_2001"]["D_role"] == "ingroup"
    assert rows["D_0084"]["D_role"] == "ingroup"
    assert rows["D_0084"]["ddLineage"] == "L3"
    assert rows["ABD_0042"]["status"] == "excluded"
    assert rows["ABD_0042"]["source_library"] == "AABBDD"
    assert rows["ABD_0042"]["excluded_reason"] == "wrong_ploidy"
    assert rows["ABD_0042"]["A_role"] == ""
    assert rows["AB_0043"]["status"] == "excluded"
    assert rows["AB_0043"]["source_library"] == "AABB"
    assert rows["AB_0043"]["excluded_reason"] == "wrong_ploidy"
    assert rows["ABD_9003"]["excluded_reason"] == "low_depth"
    assert rows["ABD_9003"]["depth"] == "0.5"
    assert rows[s.EXCLUDED_SAMPLE]["excluded_reason"] == "excluded_sample"

    expected_excluded = [
        *sorted(s.AABBDD_LIBRARY_WRONG_PLOIDY),
        "ABD_9003",
        s.EXCLUDED_SAMPLE,
        *sorted(s.AABB_LIBRARY_WRONG_PLOIDY),
    ]
    assert [row["sample"] for row in selection.excluded_rows] == expected_excluded
    assert [row["source_library"] for row in selection.excluded_rows[:13]] == [
        "AABBDD"
    ] * 13
    assert selection.excluded_rows[13]["reason"] == "low_depth"
    assert selection.excluded_rows[14]["reason"] == "excluded_sample"
    assert selection.excluded_rows[14]["source_library"] == "AABBDD"
    assert [row["source_library"] for row in selection.excluded_rows[15:]] == [
        "AABB"
    ] * 5
    assert all(
        set(row) == {"sample", "depth", "source_library", "reason"}
        for row in selection.excluded_rows
    )


def test_build_selection_rejects_changed_exclusion_scope(
    dataset: dict[str, Any],
) -> None:
    data = small_fixture()
    coverage = dict(data["coverage"])
    coverage["ABD_9003"] = 1.0
    with pytest.raises(ValueError, match="expected counts differ"):
        a.build_selection(
            data["records"],
            coverage,
            dataset["arms"],
            expected=data["expected"],
        )


def test_build_selection_rejects_wrong_ploidy_reassignment(
    dataset: dict[str, Any],
) -> None:
    data = small_fixture()
    records = copy.deepcopy(data["records"])
    for record in records:
        if record["merged_taxon"] == "ABD_0042":
            record["ploidy_group"] = "AABBDD"
    with pytest.raises(ValueError, match="not a corrected AABB"):
        a.build_selection(
            records,
            data["coverage"],
            dataset["arms"],
            expected=data["expected"],
        )


def test_build_selection_rejects_missing_explicit_exclusion(tmp_path: Path) -> None:
    data = small_fixture()
    removed = "AB_0043"
    data["records"] = [
        record for record in data["records"] if record["merged_taxon"] != removed
    ]
    del data["coverage"][removed]
    for group in ("A", "B", "Others"):
        data["groups"][group] = tuple(
            name for name in data["groups"][group] if name != removed
        )
    paths = _write_inputs(tmp_path / "removed", data)
    arms = a.load_psam_arms(paths["main_v1"])
    with pytest.raises(ValueError, match="explicit AABB-library exclusion missing"):
        a.build_selection(
            data["records"],
            data["coverage"],
            arms,
            expected=data["expected"],
        )


def test_build_selection_rejects_altered_dd_lineage(
    dataset: dict[str, Any],
) -> None:
    data = small_fixture()
    records = copy.deepcopy(data["records"])
    for record in records:
        if record["merged_taxon"] == "D_0084":
            for attribute in record["germplasm"]["attribute_values"]:
                if attribute["attribute_name"] == "ddLineage":
                    attribute["value"] = "L1"
    with pytest.raises(ValueError, match="expected L3 IDs"):
        a.build_selection(
            records,
            data["coverage"],
            dataset["arms"],
            expected=data["expected"],
        )


def test_build_selection_rejects_altered_mixed_dd_lineage(
    dataset: dict[str, Any],
) -> None:
    data = small_fixture()
    records = copy.deepcopy(data["records"])
    target = MIXED[0]
    for record in records:
        if record["merged_taxon"] == target:
            for attribute in record["germplasm"]["attribute_values"]:
                if attribute["attribute_name"] == "ddLineage":
                    attribute["value"] = "L2"
    with pytest.raises(ValueError, match="L1/L2 mixed IDs differ"):
        a.build_selection(
            records,
            data["coverage"],
            dataset["arms"],
            expected=data["expected"],
        )


def test_build_selection_rejects_partial_missing_non_dd_aa(
    dataset: dict[str, Any],
) -> None:
    mutated = tuple(
        replace(
            item,
            iids=tuple(name for name in item.iids if name != "AB_9001"),
        )
        if item.group == "A"
        else item
        for item in dataset["arms"]
    )
    with pytest.raises(ValueError, match="A arm ID set differs from its source-library union"):
        a.build_selection(
            dataset["records"],
            dataset["coverage"],
            mutated,
            expected=dataset["expected"],
        )


def test_build_selection_rejects_source_library_loss(
    dataset: dict[str, Any],
) -> None:
    data = small_fixture()
    records = copy.deepcopy(data["records"])
    for record in records:
        if record["merged_taxon"] == "AB_9001":
            record["population"] = "VMap4"
    with pytest.raises(ValueError, match="no selection library"):
        a.build_selection(
            records,
            data["coverage"],
            dataset["arms"],
            expected=data["expected"],
        )


def test_validate_run_dir_requires_fresh_canonical_dir(tmp_path: Path) -> None:
    good = tmp_path / "59run_v1_phylo_all"
    good.mkdir()
    assert a.validate_run_dir(good) == good.resolve()

    with pytest.raises(ValueError, match="absolute"):
        a.validate_run_dir("59run_v1_phylo_all")

    wrong_name = tmp_path / "59run_v1_phylo"
    wrong_name.mkdir()
    with pytest.raises(ValueError, match="NNrun_v1_phylo_all"):
        a.validate_run_dir(wrong_name)

    extra = tmp_path / "60run_v1_phylo_all"
    extra.mkdir()
    (extra / "extra.txt").write_text("x\n", encoding="utf-8")
    with pytest.raises(ValueError, match="only samples"):
        a.validate_run_dir(extra)

    nonempty = tmp_path / "61run_v1_phylo_all"
    (nonempty / "samples").mkdir(parents=True)
    (nonempty / "samples" / "A.panel.txt").write_text("x\n", encoding="utf-8")
    with pytest.raises(ValueError, match="refusing to overwrite"):
        a.validate_run_dir(nonempty)

    target = tmp_path / "62run_v1_phylo_all"
    target.mkdir()
    link = tmp_path / "63run_v1_phylo_all"
    link.symlink_to(target, target_is_directory=True)
    with pytest.raises(ValueError, match="symlink"):
        a.validate_run_dir(link)

    (tmp_path / "unused").mkdir()
    noncanonical = tmp_path / "unused" / ".." / good.name
    with pytest.raises(ValueError, match="not canonical"):
        a.validate_run_dir(noncanonical)


def test_cli_dry_run_write_refusal_and_files(
    dataset: dict[str, Any],
    tmp_path: Path,
    monkeypatch: pytest.MonkeyPatch,
    capsys: pytest.CaptureFixture[str],
) -> None:
    monkeypatch.setattr(a, "EXPECTED_ALL", SMALL_EXPECTED)
    run_dir = tmp_path / "59run_v1_phylo_all"
    run_dir.mkdir()
    argv = [
        "--run-dir",
        str(run_dir),
        "--main-v1",
        str(dataset["main_v1"]),
        "--taxa-map",
        str(dataset["taxa_map"]),
        "--germplasm",
        str(dataset["germplasm"]),
    ]

    rc = a.main([*argv, "--dry-run"])
    captured = capsys.readouterr()
    assert rc == 0, captured.err
    report = json.loads(captured.out)
    assert report["status"] == "dry_run_ok"
    assert report["counts"] == SMALL_EXPECTED
    assert set(report["outputs"]) == EXPECTED_FILES
    assert not (run_dir / "samples").exists()
    assert list(run_dir.iterdir()) == []

    rc = a.main(argv)
    captured = capsys.readouterr()
    assert rc == 0, captured.err
    report = json.loads(captured.out)
    assert report["status"] == "written"
    samples = run_dir / "samples"
    assert {path.name for path in samples.iterdir()} == EXPECTED_FILES

    assert (samples / "A.panel.txt").read_text(encoding="utf-8") == "".join(
        f"{name}\n" for name in A_PANEL
    )
    assert (samples / "B.panel.txt").read_text(encoding="utf-8") == "".join(
        f"{name}\n" for name in B_PANEL
    )
    assert (samples / "D.panel.txt").read_text(encoding="utf-8") == "".join(
        f"{name}\n" for name in D_PANEL
    )
    assert (samples / "Others.panel.txt").read_text(encoding="utf-8") == "".join(
        f"{name}\n" for name in KEPT_IDS
    )
    for group in ("A", "B", "D"):
        assert (samples / f"{group}.tree.txt").read_bytes() == (
            samples / f"{group}.panel.txt"
        ).read_bytes()
        assert (samples / f"{group}.ingroup.txt").read_text(
            encoding="utf-8"
        ) == "".join(
            f"{name}\n"
            for name in {
                "A": (
                    "ABD_9002",
                    "ABD_9001",
                    "AB_9001",
                    "DE_9002",
                    "A_9003",
                ),
                "B": ("ABD_9002", "ABD_9001", "AB_9001", "DE_9002"),
                "D": (
                    "ABD_9002",
                    "ABD_9001",
                    "D_2001",
                    "D_0084",
                    *MIXED,
                ),
            }[group]
        )
        assert all(
            line and not line.startswith("#") and "\t" not in line
            for line in (samples / f"{group}.tree.txt")
            .read_text(encoding="utf-8")
            .splitlines()
        )
    assert (samples / "B.outgroup.txt").read_text(encoding="utf-8") == "S_9001\n"
    assert (samples / "A.outgroup.txt").read_text(encoding="utf-8") == (
        "A_9001\nA_9002\n"
    )
    assert (samples / "D.outgroup.txt").read_text(encoding="utf-8") == (
        "D_1001\nD_1002\n"
    )

    all_lines = (samples / "all_samples.tsv").read_text(
        encoding="utf-8"
    ).splitlines()
    assert all_lines[0].split("\t") == list(a.ALL_COLUMNS)
    assert len(all_lines) == 37
    assert [line.split("\t")[0] for line in all_lines[1:]] == list(ALL_IDS)
    excluded_lines = (samples / "excluded.tsv").read_text(
        encoding="utf-8"
    ).splitlines()
    assert excluded_lines[0].split("\t") == list(a.EXCLUDED_COLUMNS)
    assert len(excluded_lines) == 21

    manifest = json.loads((samples / "manifest.json").read_text(encoding="utf-8"))
    assert manifest["schema"] == "v1_phylo_all_samples.v1"
    assert manifest["counts"] == SMALL_EXPECTED
    assert manifest["table_columns"] == {
        "all_samples.tsv": list(a.ALL_COLUMNS),
        "excluded.tsv": list(a.EXCLUDED_COLUMNS),
    }
    assert manifest["inputs"]["main_v1"]["psam_count"] == 45
    assert len(manifest["inputs"]["main_v1"]["psams"]) == 45
    assert manifest["inputs"]["main_v1"]["path"] == str(dataset["main_v1"])
    assert manifest["site_policy_downstream"]["mac_filter"]["minimum"] == 5
    assert manifest["fasta_policy_downstream"]["min_non_N_fraction"] == 0.5
    assert manifest["downstream_layout"]["pfile"]["dir"] == "v1_phylo"
    assert manifest["selection_rules"]["wrong_ploidy"]["AABBDD_library"] == [
        *s.AABBDD_LIBRARY_WRONG_PLOIDY
    ]
    assert manifest["selection_rules"]["wrong_ploidy"]["AABB_library"] == [
        *s.AABB_LIBRARY_WRONG_PLOIDY
    ]
    assert "58run_v1_phylo" in manifest["selection_rules"]["history"]
    assert manifest["checks"]["expected_counts_verified"] is True
    assert manifest["files"] == {
        name: hashlib.sha256(
            (samples / name).read_bytes()
        ).hexdigest()
        for name in sorted(EXPECTED_FILES - {"manifest.json", "SHA256SUMS"})
    }

    checksum_lines = (samples / "SHA256SUMS").read_text(
        encoding="utf-8"
    ).splitlines()
    entries = {
        name: digest
        for digest, name in (line.split("  ", 1) for line in checksum_lines)
    }
    assert len(entries) == 16
    assert set(entries) == EXPECTED_FILES - {"SHA256SUMS"}
    for name, digest in entries.items():
        assert hashlib.sha256((samples / name).read_bytes()).hexdigest() == digest

    before = {path.name: path.read_bytes() for path in samples.iterdir()}
    rc = a.main(argv)
    captured = capsys.readouterr()
    assert rc == 2
    assert "refusing to overwrite" in captured.err
    after = {path.name: path.read_bytes() for path in samples.iterdir()}
    assert after == before
