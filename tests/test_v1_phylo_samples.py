"""V1_phylo sample-list selection: libraries, exclusions, outgroups and files."""

from __future__ import annotations

import hashlib
import json
from pathlib import Path

import pytest

from scripts import v1_phylo_samples as v1

def _record(
    name: str,
    *,
    ploidy: str,
    population: str = "VMap3",
    evolution: str = "",
    depth: float = 2.0,
) -> dict:
    return {
        "merged_taxon": name,
        "population": population,
        "ploidy_group": ploidy,
        "source_taxa": [name],
        "depth": depth,
        "germplasm": {
            "attribute_values": [
                {"attribute_name": "ploidy_classified", "value": ploidy},
                {"attribute_name": "evolution_classified", "value": evolution},
            ]
        },
    }


def _synthetic_records() -> list[dict]:
    records: list[dict] = []
    for name in v1.AABBDD_LIBRARY_WRONG_PLOIDY:
        records.append(
            _record(name, ploidy="AABB", evolution="corrected AABB")
        )
    for name in v1.AABB_LIBRARY_WRONG_PLOIDY:
        records.append(_record(name, ploidy="AA", evolution="corrected AA"))
    records.extend(
        [
            _record("ABD_9001", ploidy="AABBDD", evolution="Cultivar"),
            _record("wj_1A", ploidy="AABBDD", evolution="Other hexaploids"),
            _record("ABD_9002", ploidy="AABBDD", evolution="Cultivar", depth=0.5),
            _record(
                v1.EXCLUDED_SAMPLE,
                ploidy="AABBDD",
                evolution="Cultivar",
                depth=5.0,
            ),
            _record("AB_9001", ploidy="AABB", evolution="Durum"),
            _record("DE9001", ploidy="AABB", evolution="Domesticated emmer"),
            _record("Du9001", ploidy="AABB", evolution="Durum"),
            _record("WE9001", ploidy="AABB", evolution="Wild emmer"),
            _record("A_9001", ploidy="AA", evolution="wild einkorn"),
            _record("A_9002", ploidy="AA", evolution="urartu"),
            _record("S_9001", ploidy="SS", evolution="speltoides"),
            _record("D_9001", ploidy="DD", evolution="strangulata (L2)"),
            _record("D_9002", ploidy="DD", evolution="tauschii (L1/L3)"),
        ]
    )
    return records


SYNTHETIC_EXPECTED = {
    "input": 31,
    "libraries": {
        "AABBDD": {"total": 17, "kept": 2, "excluded": 15},
        "AABB": {"total": 9, "kept": 4, "excluded": 5},
        "outgroup_A": {"total": 2, "kept": 1, "excluded": 1},
        "outgroup_B": {"total": 1, "kept": 1, "excluded": 0},
        "outgroup_D": {"total": 2, "kept": 1, "excluded": 1},
    },
    "core": {"A": 6, "B": 6, "D": 2},
    "outgroup": {"A": 1, "B": 1, "D": 1},
    "tree": {"A": 7, "B": 7, "D": 3},
    "wj_in_core": {"A": 1, "B": 1, "D": 1},
    "hexaploid": 2,
    "tetraploid": 4,
    "tetraploid_prefixes": {"AB_": 1, "DE": 1, "Du": 1, "WE": 1},
    "excluded_total": 22,
    "reasons": {
        "wrong_ploidy": 18,
        "low_depth": 1,
        "excluded_sample": 1,
        "urartu": 1,
        "not_L2": 1,
    },
}

OUTPUT_NAMES = sorted(
    [
        *(f"{sg}.{kind}.txt" for sg in ("A", "B", "D") for kind in ("core", "outgroup", "tree")),
        "exclusion_audit.tsv",
        "manifest.json",
        "SHA256SUMS",
    ]
)


def _write_inputs(root: Path, records: list[dict]) -> tuple[Path, Path]:
    taxa_map = root / "final.ALL.taxaBamMap.txt"
    lines = ["Taxa\tCoverage-Of-All-Bams\tBams"]
    for record in sorted(records, key=lambda item: item["merged_taxon"]):
        lines.append(
            f"{record['merged_taxon']}\t{record['depth']}\t/bam/{record['merged_taxon']}.bam"
        )
    taxa_map.write_text("\n".join(lines) + "\n", encoding="utf-8")
    germplasm = root / "anno_merged_layer2_germplasm.json"
    germplasm.write_text(
        json.dumps({"count": len(records), "germplasms": records}),
        encoding="utf-8",
    )
    return taxa_map, germplasm


@pytest.fixture
def synthetic_selection():
    records = _synthetic_records()
    coverage = {record["merged_taxon"]: record["depth"] for record in records}
    return v1.build_sample_selection(
        records, coverage, expected=SYNTHETIC_EXPECTED
    )


def test_explicit_lists_are_13_plus_5_and_unique():
    assert len(v1.AABBDD_LIBRARY_WRONG_PLOIDY) == 13
    assert len(v1.AABB_LIBRARY_WRONG_PLOIDY) == 5
    assert len(v1.EXPLICIT_EXCLUSIONS) == 18
    assert not (
        set(v1.AABBDD_LIBRARY_WRONG_PLOIDY)
        & set(v1.AABB_LIBRARY_WRONG_PLOIDY)
    )


def test_selection_lists_summary_and_audit(synthetic_selection):
    selection = synthetic_selection
    assert selection.summary == SYNTHETIC_EXPECTED

    hexaploids = ["ABD_9001", "wj_1A"]
    tetraploids = ["AB_9001", "DE9001", "Du9001", "WE9001"]
    assert selection.lists["core"]["A"] == sorted(hexaploids + tetraploids)
    assert selection.lists["core"]["B"] == sorted(hexaploids + tetraploids)
    assert selection.lists["core"]["D"] == sorted(hexaploids)
    assert selection.lists["outgroup"] == {
        "A": ["A_9001"],
        "B": ["S_9001"],
        "D": ["D_9001"],
    }
    assert selection.lists["tree"]["A"] == sorted(
        selection.lists["core"]["A"] + selection.lists["outgroup"]["A"]
    )
    assert selection.lists["tree"]["B"] == sorted(
        selection.lists["core"]["B"] + selection.lists["outgroup"]["B"]
    )
    assert selection.lists["tree"]["D"] == sorted(
        selection.lists["core"]["D"] + selection.lists["outgroup"]["D"]
    )

    audit = {row["merged_taxon"]: row for row in selection.audit_rows}
    assert audit["ABD_0042"]["library"] == "AABBDD"
    assert audit["ABD_0042"]["reason"] == "wrong_ploidy"
    assert audit["AB_0043"]["library"] == "AABB"
    assert audit["AB_0043"]["reason"] == "wrong_ploidy"
    assert audit["ABD_9002"]["reason"] == "low_depth"
    assert audit[v1.EXCLUDED_SAMPLE]["reason"] == "excluded_sample"
    assert audit["A_9002"]["reason"] == "urartu"
    assert audit["D_9002"]["reason"] == "not_L2"
    assert all(
        name not in set().union(*(
            set(table[sg]) for table in selection.lists.values() for sg in ("A", "B", "D")
        ))
        for name in v1.EXPLICIT_EXCLUSIONS
    )
    assert selection.samples["ABD_0042"].ploidy_classified == "AABB"


def test_site_policy_records_main_v1_mac_and_core_scope():
    assert v1.SITE_POLICY["source"] == "main_v1"
    assert v1.SITE_POLICY["site_universe"] == "PopDep keep80"
    assert v1.SITE_POLICY["mac_filter"]["minimum"] == 5
    assert (
        v1.SITE_POLICY["mac_filter"]["recompute_on"]
        == "per-subgenome core after sample removal"
    )
    assert "heterozygous genotypes still count" in v1.SITE_POLICY["mac_filter"]["genotypes"]
    assert "do not use" in v1.SITE_POLICY["mac_filter"]["do_not_use"].lower()
    assert v1.SITE_POLICY["excess_heterozygosity_filter"] == {
        "F": 0.6,
        "P": 1e-06,
        "scope": "per-subgenome core only",
    }
    assert "do not participate" in v1.SITE_POLICY["outgroups"]


def test_validate_selected_lists_catches_duplicates_missing_and_cross_group(
    synthetic_selection,
):
    def clone(lists):
        return {
            kind: {sg: list(ids) for sg, ids in table.items()}
            for kind, table in lists.items()
        }

    duplicate = clone(synthetic_selection.lists)
    duplicate["core"]["A"].append(duplicate["core"]["A"][0])
    with pytest.raises(ValueError, match="duplicate"):
        v1.validate_selected_lists(duplicate, synthetic_selection.samples)

    missing = clone(synthetic_selection.lists)
    missing["core"]["A"].append("NOT_IN_ANNOTATION")
    with pytest.raises(ValueError, match="missing"):
        v1.validate_selected_lists(missing, synthetic_selection.samples)

    cross_group = clone(synthetic_selection.lists)
    cross_group["core"]["A"].append(synthetic_selection.lists["outgroup"]["A"][0])
    with pytest.raises(ValueError, match="core"):
        v1.validate_selected_lists(cross_group, synthetic_selection.samples)


def test_read_taxa_map_and_germplasm_reject_duplicates(tmp_path: Path):
    taxa_map = tmp_path / "map.txt"
    taxa_map.write_text(
        "Taxa\tCoverage-Of-All-Bams\tBams\n"
        "ABD_1\t2.0\t/a.bam\n"
        "ABD_1\t3.0\t/b.bam\n",
        encoding="utf-8",
    )
    with pytest.raises(ValueError, match="duplicate"):
        v1.read_taxa_map(taxa_map)

    germplasm = tmp_path / "germplasm.json"
    germplasm.write_text(
        json.dumps(
            {
                "count": 2,
                "germplasms": [
                    {"merged_taxon": "ABD_1"},
                    {"merged_taxon": "ABD_1"},
                ],
            }
        ),
        encoding="utf-8",
    )
    with pytest.raises(ValueError, match="duplicate"):
        v1.read_germplasm(germplasm)


def test_build_selection_rejects_missing_coverage():
    records = _synthetic_records()
    coverage = {record["merged_taxon"]: record["depth"] for record in records}
    del coverage["ABD_9001"]
    with pytest.raises(ValueError, match="missing from map"):
        v1.build_sample_selection(records, coverage, expected=None)


def test_cli_dry_run_writes_nothing_and_formal_outputs_are_exact(
    tmp_path: Path, monkeypatch, capsys
):
    records = _synthetic_records()
    taxa_map, germplasm = _write_inputs(tmp_path, records)
    monkeypatch.setattr(v1, "EXPECTED_V1_PHYLO", SYNTHETIC_EXPECTED)

    dry_run_dir = tmp_path / "01run_v1_phylo"
    dry_run_dir.mkdir()
    rc = v1.main(
        [
            "--run-dir",
            str(dry_run_dir),
            "--taxa-map",
            str(taxa_map),
            "--germplasm",
            str(germplasm),
            "--dry-run",
        ]
    )
    assert rc == 0
    assert list(dry_run_dir.iterdir()) == []
    report = json.loads(capsys.readouterr().out)
    assert report["status"] == "dry_run_ok"
    assert sorted(report["outputs"]) == OUTPUT_NAMES
    assert report["counts"] == SYNTHETIC_EXPECTED
    assert report["site_policy_downstream"]["source"] == "main_v1"

    run_dir = tmp_path / "02run_v1_phylo"
    run_dir.mkdir()
    rc = v1.main(
        [
            "--run-dir",
            str(run_dir),
            "--taxa-map",
            str(taxa_map),
            "--germplasm",
            str(germplasm),
        ]
    )
    assert rc == 0
    samples = run_dir / "samples"
    assert sorted(path.name for path in samples.iterdir()) == OUTPUT_NAMES

    core_a = (samples / "A.core.txt").read_text(encoding="utf-8").splitlines()
    assert core_a == sorted(core_a)
    assert len(core_a) == 6
    assert all(not line.startswith("#") for line in core_a)
    tree_a = (samples / "A.tree.txt").read_text(encoding="utf-8").splitlines()
    assert len(tree_a) == 7
    assert set(core_a) < set(tree_a)

    manifest = json.loads((samples / "manifest.json").read_text(encoding="utf-8"))
    assert manifest["schema"] == "v1_phylo_samples.v1"
    assert manifest["counts"] == SYNTHETIC_EXPECTED
    assert manifest["site_policy_downstream"]["source"] == "main_v1"
    assert manifest["checks"]["expected_counts_verified"] is True

    sums = {}
    for line in (samples / "SHA256SUMS").read_text(encoding="utf-8").splitlines():
        digest, name = line.split("  ", 1)
        sums[name] = digest
    assert len(sums) == 11
    assert "SHA256SUMS" not in sums
    for name, digest in sums.items():
        assert hashlib.sha256((samples / name).read_bytes()).hexdigest() == digest

    before = {path.name: path.read_bytes() for path in samples.iterdir()}
    rc = v1.main(
        [
            "--run-dir",
            str(run_dir),
            "--taxa-map",
            str(taxa_map),
            "--germplasm",
            str(germplasm),
        ]
    )
    assert rc == 2
    after = {path.name: path.read_bytes() for path in samples.iterdir()}
    assert before == after
