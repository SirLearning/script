"""Synthetic tests for the D-only 4DTv matrix extension runner."""

from __future__ import annotations

import csv
import hashlib
import json
from pathlib import Path

import pytest

from scripts import v1_phylo_4dtv as base
from scripts import v1_phylo_d_fasta as dfa

ARM_NUMBERS = base.SUBGENOME_ARMS["D"]
OLD_SAMPLES = ("OLD_1", "OLD_2", "OLD_3", "OLD_4", "OLD_5", "OLD_6")
OLD_CORE = OLD_SAMPLES[:4]
OLD_OUTGROUP = OLD_SAMPLES[4:]
ADDED_INGROUP = ("ADD_IN",)
ADDED_OUTGROUP = ("ADD_OUT1", "ADD_OUT2")
ADDED = ADDED_INGROUP + ADDED_OUTGROUP
NEW_INGROUP = OLD_SAMPLES + ADDED_INGROUP
NEW_OUTGROUP = ADDED_OUTGROUP
# Deliberately not an old prefix or a sorted list.
NEW_TREE = (
    "ADD_OUT1",
    "OLD_3",
    "ADD_IN",
    "OLD_1",
    "ADD_OUT2",
    "OLD_5",
    "OLD_2",
    "OLD_6",
    "OLD_4",
)
MAIN_EXTRAS = ("EXTRA_1", "EXTRA_2")
MAIN_SAMPLES = (
    "EXTRA_1",
    "OLD_4",
    "ADD_OUT2",
    "OLD_2",
    "ADD_IN",
    "EXTRA_2",
    "ADD_OUT1",
    "OLD_6",
    "OLD_1",
    "OLD_5",
    "OLD_3",
)
EXPECTATIONS = dfa.Expectations(
    old_tree_samples=6,
    old_core_samples=4,
    old_outgroup_samples=2,
    sites=28,
    ingroup_samples=7,
    outgroup_samples=2,
    tree_samples=9,
    added_samples=3,
    added_ingroup_samples=1,
    added_outgroup_samples=2,
)
RUN_FINGERPRINT = "run_test_d"


def _write_text(path: Path, text: str) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(text, encoding="utf-8")


def _write_json(path: Path, payload: dict) -> None:
    _write_text(path, json.dumps(payload, indent=2, sort_keys=True) + "\n")


def _meta(path: Path) -> dict:
    return {"bytes": path.stat().st_size, "sha256": base.sha256_file(path)}


def _bed_bytes(rows: list[list[int]], n_samples: int) -> bytes:
    bytes_per_sample = (n_samples + 3) // 4
    result = bytearray(b"\x6c\x1b\x01")
    for codes in rows:
        row = bytearray(bytes_per_sample)
        for index, code in enumerate(codes):
            row[index // 4] |= code << (2 * (index % 4))
        result.extend(row)
    return bytes(result)


def _sites(number: int) -> tuple[dict[str, object], dict[str, object]]:
    arm = base.arm_name(number)
    p0 = 1000 + number * 100
    p1 = 2000 + number * 100
    return (
        {
            "arm": arm,
            "arm_number": number,
            "site_index": 0,
            "pos": p0,
            "id": f"{number}-{p0}",
            "ref": "A",
            "alt": "G",
            "a1_is_ref": number % 2 == 0,
        },
        {
            "arm": arm,
            "arm_number": number,
            "site_index": 1,
            "pos": p1,
            "id": f"{number}-{p1}",
            "ref": "C",
            "alt": "T",
            "a1_is_ref": number % 2 != 0,
        },
    )


def _all_sites() -> list[dict[str, object]]:
    sites: list[dict[str, object]] = []
    for number in ARM_NUMBERS:
        sites.extend(_sites(number))
    return sites


def _old_sequence(sample_index: int) -> str:
    bases = []
    for group_index in range(len(ARM_NUMBERS) * 2):
        if (sample_index + group_index) % 11 == 0:
            bases.append("N")
        else:
            bases.append("ACGT"[(sample_index * 3 + group_index * 2) % 4])
    return "".join(bases)


def _old_sequences() -> dict[str, str]:
    return {
        sample: _old_sequence(index)
        for index, sample in enumerate(OLD_SAMPLES)
    }


def _desired_base(sample: str, site: dict[str, object]) -> str:
    site_index = int(site["site_index"])
    ref = str(site["ref"])
    alt = str(site["alt"])
    if sample == "ADD_IN":
        return ref if site_index == 0 else alt
    if sample == "ADD_OUT1":
        return "N" if site_index == 0 else ref
    if sample == "ADD_OUT2":
        return alt if site_index == 0 else "N"
    raise AssertionError(sample)


def _encode_base(
    base_value: str, site: dict[str, object], *, n_code: int
) -> int:
    ref = str(site["ref"])
    alt = str(site["alt"])
    a1_is_ref = bool(site["a1_is_ref"])
    if base_value == ref:
        return 0 if a1_is_ref else 3
    if base_value == alt:
        return 3 if a1_is_ref else 0
    if base_value == "N":
        return n_code
    raise AssertionError(base_value)


def _added_expected(
    all_n_sample: str | None,
) -> dict[str, str]:
    all_sites = _all_sites()
    result: dict[str, str] = {}
    for sample in ADDED:
        sequence = []
        for site in all_sites:
            if sample == all_n_sample:
                sequence.append("N")
            else:
                sequence.append(_desired_base(sample, site))
        result[sample] = "".join(sequence)
    return result


def _site_row(
    arm: str,
    number: int,
    pos: int,
    ref: str,
    alt: str,
    usable: bool,
) -> list[str]:
    record = {
        "arm": arm,
        "chrom": number,
        "pos": pos,
        "id": f"{number}-{pos}",
        "ref": ref,
        "alt": alt,
        "ts_tv": "Ts" if frozenset((ref, alt)) in base.TRANSITIONS else "Tv",
        "core_n": 4,
        "core_hom_ref": 2,
        "core_het": 1,
        "core_hom_alt": 1,
        "core_missing": 0,
        "core_hom_called": 4,
        "core_call_frac": "1.000000",
        "core_variable": 1,
        "outgroup_n": 2,
        "outgroup_hom_ref": 1,
        "outgroup_het": 0,
        "outgroup_hom_alt": 1,
        "outgroup_missing": 0,
        "usable": int(usable),
        "reason": "usable" if usable else "not_variable_core",
    }
    return [str(record[column]) for column in base.SITE_COLUMNS]


def build_fixture(
    tmp_path: Path,
    *,
    all_n_sample: str | None = None,
    omit_main_sample: str | None = None,
    bad_bim: tuple[int, int] | None = None,
    bad_pvar: tuple[int, int] | None = None,
) -> dict[str, object]:
    run_dir = tmp_path / "58run_v1_phylo"
    pfile_dir = run_dir / "v1_phylo"
    main_v1 = tmp_path / "main_v1"
    d_dir = run_dir / "D_L1"
    d_samples = d_dir / "samples"
    old_group_dir = run_dir / "fourdtv" / "by_group" / "D"
    for path in (pfile_dir, main_v1, d_samples):
        path.mkdir(parents=True, exist_ok=True)

    old_sequences = _old_sequences()
    all_sites = _all_sites()
    old_n = {
        sample: sequence.count("N") for sample, sequence in old_sequences.items()
    }
    added_expected = _added_expected(all_n_sample)
    main_samples = tuple(
        sample for sample in MAIN_SAMPLES if sample != omit_main_sample
    )
    if omit_main_sample is None:
        assert len(main_samples) == len(MAIN_SAMPLES)
    n_samples = len(main_samples)

    arm_dones: dict[int, dict] = {}
    for number in ARM_NUMBERS:
        arm = base.arm_name(number)
        sites = _sites(number)
        selected_by_pos = {int(site["pos"]): site for site in sites}
        main_positions = sorted(
            [int(site["pos"]) - 1 for site in sites]
            + [int(site["pos"]) for site in sites]
            + [int(site["pos"]) + 1 for site in sites]
        )
        # This deliberately adds extra rows before, between, and after the
        # selected sites, so BED row indices are not CSV/1-based indices.
        assert main_positions.index(int(sites[0]["pos"])) == 1
        assert main_positions.index(int(sites[1]["pos"])) == 4
        main_row_defs: list[dict[str, object]] = []
        for pos in main_positions:
            selected = selected_by_pos.get(pos)
            if selected is None:
                main_row_defs.append(
                    {
                        "arm": arm,
                        "arm_number": number,
                        "pos": pos,
                        "id": f"{number}-{pos}",
                        "ref": "A",
                        "alt": "C",
                        "a1_is_ref": True,
                        "selected": False,
                    }
                )
            else:
                main_row_defs.append(dict(selected, selected=True))

        bad_arm = bad_bim is not None and bad_bim[0] == number
        bad_pvar_arm = bad_pvar is not None and bad_pvar[0] == number
        bim_lines = []
        pvar_lines = ["#CHROM\tPOS\tID\tREF\tALT\tINFO\n"]
        for row in main_row_defs:
            ref = str(row["ref"])
            alt = str(row["alt"])
            a1_is_ref = bool(row["a1_is_ref"])
            a1, a2 = (ref, alt) if a1_is_ref else (alt, ref)
            pvar_ref, pvar_alt = ref, alt
            if bad_arm and row["selected"] and int(row["site_index"]) == int(bad_bim[1]):  # type: ignore[index]
                a1, a2 = "C", "T"
            if bad_pvar_arm and row["selected"] and int(row["site_index"]) == int(bad_pvar[1]):  # type: ignore[index]
                pvar_ref, pvar_alt = "C", "T"
            bim_lines.append(
                f"{number}\t{row['id']}\t0\t{row['pos']}\t{a1}\t{a2}\n"
            )
            pvar_lines.append(
                f"{number}\t{row['pos']}\t{row['id']}\t{pvar_ref}\t{pvar_alt}\tINFO\n"
            )
        _write_text(main_v1 / f"{arm}.plink.bim", "".join(bim_lines))
        _write_text(main_v1 / f"{arm}.plink2.pvar", "".join(pvar_lines))

        fam_lines = "".join(f"0\t{sample}\t0\t0\t0\t-9\n" for sample in main_samples)
        psam = "#IID\tSEX\n" + "".join(f"{sample}\t0\n" for sample in main_samples)
        _write_text(main_v1 / f"{arm}.plink.fam", fam_lines)
        _write_text(main_v1 / f"{arm}.plink2.psam", psam)

        bed_rows: list[list[int]] = []
        for row in main_row_defs:
            codes = []
            for sample in main_samples:
                if row["selected"] and sample in ADDED:
                    if sample == all_n_sample:
                        base_value = "N"
                    else:
                        base_value = _desired_base(sample, row)
                    n_code = 2 if sample == "ADD_OUT1" else 1
                    codes.append(_encode_base(base_value, row, n_code=n_code))
                else:
                    codes.append(1)
            bed_rows.append(codes)
        (main_v1 / f"{arm}.plink.bed").write_bytes(_bed_bytes(bed_rows, n_samples))

        # Final per-arm PFILE inputs are fingerprinted by the old arm done.json.
        _write_text(
            pfile_dir / f"{arm}.plink2.pvar",
            "#CHROM\tPOS\tID\tREF\tALT\n"
            + "".join(
                f"{number}\t{site['pos']}\t{site['id']}\t{site['ref']}\t{site['alt']}\n"
                for site in sites
            ),
        )
        _write_text(
            pfile_dir / f"{arm}.plink2.psam",
            "#IID\tSEX\n" + "".join(f"{sample}\t0\n" for sample in OLD_SAMPLES),
        )
        (pfile_dir / f"{arm}.plink2.pgen").write_bytes(b"PGEN")

        arm_dir = run_dir / "fourdtv" / "by_arm" / arm
        arm_dir.mkdir(parents=True, exist_ok=True)
        candidate_rows = [
            _site_row(arm, number, int(sites[0]["pos"]) - 50, "A", "G", False),
            _site_row(arm, number, int(sites[0]["pos"]), "A", "G", True),
            _site_row(arm, number, int(sites[1]["pos"]), "C", "T", True),
        ]
        with (arm_dir / "sites.tsv").open("w", encoding="utf-8", newline="") as handle:
            writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
            writer.writerow(base.SITE_COLUMNS)
            writer.writerows(candidate_rows)
        _write_text(
            arm_dir / "sites.txt",
            "".join(f"{number}-{int(site['pos'])}\n" for site in sites),
        )

        arm_old_sequences: dict[str, str] = {}
        arm_start = (ARM_NUMBERS.index(number)) * 2
        for sample in OLD_SAMPLES:
            arm_old_sequences[sample] = old_sequences[sample][arm_start : arm_start + 2]
        tree_lines = [
            f">{sample}\n{arm_old_sequences[sample]}\n" for sample in OLD_SAMPLES
        ]
        _write_text(arm_dir / "tree.fa", "".join(tree_lines))
        arm_audit_lines = [
            "arm\torder\tsample\tn_sites\tn_N\tn_acgt\tall_N"
        ]
        for order, sample in enumerate(OLD_SAMPLES):
            sequence = arm_old_sequences[sample]
            n_n = sequence.count("N")
            arm_audit_lines.append(
                f"{arm}\t{order}\t{sample}\t2\t{n_n}\t{2 - n_n}\t{int(n_n == 2)}"
            )
        _write_text(arm_dir / "sample_audit.tsv", "\n".join(arm_audit_lines) + "\n")

        outputs = {
            name: _meta(arm_dir / name)
            for name in ("sites.tsv", "sites.txt", "sample_audit.tsv", "tree.fa")
        }
        paths = base.resolve_arm_paths(
            base.arm_paths(number, run_dir, pfile_dir, main_v1)
        )
        arm_done = {
            "schema": base.ARM_SCHEMA,
            "status": "complete",
            "arm": arm,
            "arm_number": number,
            "subgenome": "D",
            "legacy_inputs": {
                name: {"path": str(path)}
                for name, path in (
                    ("final_pgen", paths.final_pgen),
                    ("final_pvar", paths.final_pvar),
                    ("final_psam", paths.final_psam),
                )
            },
            "input_fingerprints": base._arm_input_fingerprints(paths),
            "outputs": outputs,
            "counts": {"usable_sites": 2},
            "checks": [{"check": "synthetic", "observed": True, "expected": True, "ok": True, "detail": ""}],
            "run_fingerprint": RUN_FINGERPRINT,
            "script_sha256": base.sha256_file(Path(base.__file__)),
        }
        _write_json(arm_dir / "done.json", arm_done)
        arm_dones[number] = arm_done

    old_group_dir.mkdir(parents=True, exist_ok=True)
    group_sites_text = "".join(
        f"{site['id']}\n" for site in all_sites
    )
    _write_text(old_group_dir / "D.4dtv.sites.txt", group_sites_text)
    _write_text(
        old_group_dir / "D.4dtv.fa",
        "".join(f">{sample}\n{old_sequences[sample]}\n" for sample in OLD_SAMPLES),
    )
    audit_lines = ["subgenome\torder\tsample\tn_sites\tn_N\tn_acgt\tall_N"]
    for order, sample in enumerate(OLD_SAMPLES):
        n_n = old_n[sample]
        audit_lines.append(
            f"D\t{order}\t{sample}\t28\t{n_n}\t{28 - n_n}\t{int(n_n == 28)}"
        )
    _write_text(old_group_dir / "D.sample_audit.tsv", "\n".join(audit_lines) + "\n")

    site_audit_lines = ["arm\tchrom\tpos\tid\tusable"]
    for number in ARM_NUMBERS:
        arm = base.arm_name(number)
        for site in _sites(number):
            site_audit_lines.append(
                f"{arm}\t{number}\t{site['pos']}\t{site['id']}\t1"
            )
    _write_text(
        old_group_dir / "D.site_audit.tsv",
        "\n".join(site_audit_lines) + "\n",
    )
    _write_text(
        old_group_dir / "D.checks.tsv",
        "check\tobserved\texpected\tok\tdetail\n"
        "synthetic\tTrue\tTrue\tTrue\t\n",
    )
    _write_json(
        old_group_dir / "D.summary.json",
        {"schema": "synthetic", "subgenome": "D", "tree_samples": len(OLD_SAMPLES)},
    )

    group_done = {
        "schema": base.GROUP_SCHEMA,
        "status": "complete",
        "subgenome": "D",
        "arms": [base.arm_name(number) for number in ARM_NUMBERS],
        "checks": [{"check": "synthetic", "observed": True, "expected": True, "ok": True, "detail": ""}],
        "tree_samples": len(OLD_SAMPLES),
        "core_samples": len(OLD_CORE),
        "outgroup_samples": len(OLD_OUTGROUP),
        "usable_sites": 28,
        "counts": {"usable_sites": 28, "all_N_leaves": 0},
        "arm_run_fingerprints": {base.arm_name(number): RUN_FINGERPRINT for number in ARM_NUMBERS},
        "input_fingerprints": base._group_input_fingerprints(
            run_dir, ARM_NUMBERS, arm_dones
        ),
        "outputs": {
            name: _meta(old_group_dir / name)
            for name in (
                "D.4dtv.fa",
                "D.4dtv.sites.txt",
                "D.checks.tsv",
                "D.sample_audit.tsv",
                "D.site_audit.tsv",
                "D.summary.json",
            )
        },
        "script_sha256": base.sha256_file(Path(base.__file__)),
        "run_fingerprint": RUN_FINGERPRINT,
    }
    _write_json(old_group_dir / "done.json", group_done)

    _write_text(d_samples / "D.ingroup.txt", "".join(f"{sample}\n" for sample in NEW_INGROUP))
    _write_text(d_samples / "D.outgroup.txt", "".join(f"{sample}\n" for sample in NEW_OUTGROUP))
    _write_text(d_samples / "D.tree.txt", "".join(f"{sample}\n" for sample in NEW_TREE))

    expected_tree_sequences: dict[str, str] = dict(old_sequences)
    expected_tree_sequences.update(added_expected)
    fasta_bytes = "".join(
        f">{sample}\n{expected_tree_sequences[sample]}\n" for sample in NEW_TREE
    )
    site_map_rows = []
    for site_order, site in enumerate(all_sites):
        main_row_index = 1 if int(site["site_index"]) == 0 else 4
        ref = str(site["ref"])
        alt = str(site["alt"])
        a1_is_ref = bool(site["a1_is_ref"])
        a1, a2 = (ref, alt) if a1_is_ref else (alt, ref)
        site_map_rows.append(
            {
                "site_order": site_order,
                "arm": site["arm"],
                "sites_tsv_row": int(site["site_index"]) + 2,
                "arm_site_order": site["site_index"],
                "main_bim_row": main_row_index,
                "id": site["id"],
                "chrom": site["arm_number"],
                "pos": site["pos"],
                "ref": ref,
                "alt": alt,
                "a1": a1,
                "a2": a2,
                "a1_is_ref": int(a1_is_ref),
            }
        )
    return {
        "tmp_path": tmp_path,
        "run_dir": run_dir,
        "pfile_dir": pfile_dir,
        "main_v1": main_v1,
        "d_dir": d_dir,
        "old_group_dir": old_group_dir,
        "old_sequences": old_sequences,
        "old_n": old_n,
        "added_expected": added_expected,
        "expected_tree_sequences": expected_tree_sequences,
        "fasta_bytes": fasta_bytes,
        "site_map_rows": site_map_rows,
        "all_n_sample": all_n_sample,
        "omit_main_sample": omit_main_sample,
        "bad_bim": bad_bim,
        "bad_pvar": bad_pvar,
    }


def _parse_tsv(path: Path) -> list[dict[str, str]]:
    with path.open(encoding="utf-8", newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def test_preflight_is_read_only(tmp_path: Path) -> None:
    fixture = build_fixture(tmp_path)
    run_dir = fixture["run_dir"]
    assert isinstance(run_dir, Path)
    before = {
        str(path): (path.stat().st_size, base.sha256_file(path))
        for path in run_dir.rglob("*")
        if path.is_file()
    }
    report = dfa.run_stage(
        run_dir,
        fixture["main_v1"],
        execute=False,
        expectations=EXPECTATIONS,
    )
    assert report["status"] == "preflight_ok"
    assert report["counts"]["tree_samples"] == 9
    assert not (fixture["d_dir"] / "fourdtv").exists()
    after = {
        str(path): (path.stat().st_size, base.sha256_file(path))
        for path in run_dir.rglob("*")
        if path.is_file()
    }
    assert after == before


def test_execute_builds_exact_matrix(tmp_path: Path) -> None:
    fixture = build_fixture(tmp_path)
    report = dfa.run_stage(
        fixture["run_dir"],
        fixture["main_v1"],
        execute=True,
        expectations=EXPECTATIONS,
    )
    assert report["status"] == "complete"
    out_dir = fixture["d_dir"] / "fourdtv"
    assert (out_dir / "done.json").is_file()
    assert {path.name for path in out_dir.iterdir()} == set(dfa.OUTPUT_FILES) | {"done.json"}
    assert not (out_dir / "extra.tsv").exists()

    fasta_bytes = (out_dir / "D.4dtv.fa").read_bytes()
    assert fasta_bytes == fixture["fasta_bytes"].encode("ascii")
    assert (out_dir / "D.4dtv.sites.txt").read_bytes() == (
        fixture["old_group_dir"] / "D.4dtv.sites.txt"
    ).read_bytes()

    sample_rows = _parse_tsv(out_dir / "D.sample_audit.tsv")
    assert len(sample_rows) == len(NEW_TREE)
    assert tuple(sample_rows[0])[:7] == base.SAMPLE_GROUP_COLUMNS
    assert [row["sample"] for row in sample_rows] == list(NEW_TREE)
    assert all(row["role"] in ("ingroup", "outgroup") for row in sample_rows)
    assert [
        int(row["old_tree_member"]) for row in sample_rows
    ] == [int(sample in OLD_SAMPLES) for sample in NEW_TREE]
    for row, sample in zip(sample_rows, NEW_TREE):
        expected = fixture["expected_tree_sequences"][sample]
        assert int(row["n_N"]) == expected.count("N")
        assert int(row["all_N"]) == int(expected.count("N") == 28)

    shared_rows = _parse_tsv(out_dir / "D.shared_GT_identity.tsv")
    assert len(shared_rows) == len(OLD_SAMPLES)
    assert [row["sample"] for row in shared_rows] == [
        sample for sample in NEW_TREE if sample in OLD_SAMPLES
    ]
    for row in shared_rows:
        sample = row["sample"]
        sequence = fixture["old_sequences"][sample]
        digest = hashlib.sha256(sequence.encode("ascii")).hexdigest()
        assert row["old_sha256"] == digest
        assert row["new_sha256"] == digest
        assert row["identical"] == "1"
        assert row["old_order"] == str(OLD_SAMPLES.index(sample))
        assert row["n_N"] == str(sequence.count("N"))

    new_tip_rows = _parse_tsv(out_dir / "D.new_tip_GT_audit.tsv")
    assert len(new_tip_rows) == len(ADDED)
    assert [row["sample"] for row in new_tip_rows] == [
        sample for sample in NEW_TREE if sample in ADDED
    ]
    for row in new_tip_rows:
        sample = row["sample"]
        assert row["role"] == ("outgroup" if sample in ADDED_OUTGROUP else "ingroup")
        assert int(row["n_N"]) == int(fixture["added_expected"][sample].count("N"))
        for number in ARM_NUMBERS:
            arm = base.arm_name(number)
            expected_arm_n = (
                1 if sample in ("ADD_OUT1", "ADD_OUT2") else 0
            )
            assert int(row[f"{arm}_n_N"]) == expected_arm_n

    site_rows = _parse_tsv(out_dir / "D.site_audit.tsv")
    assert len(site_rows) == len(ARM_NUMBERS) * 2
    for expected, actual in zip(fixture["site_map_rows"], site_rows):
        for key, value in expected.items():
            assert actual[key] == str(value)

    checked = _parse_tsv(out_dir / "D.checks.tsv")
    assert checked
    assert all(row["ok"] == "True" for row in checked)

    done = json.loads((out_dir / "done.json").read_text(encoding="utf-8"))
    assert done["schema"] == dfa.DONE_SCHEMA
    assert done["status"] == "complete"
    assert done["subgenome"] == "D"
    assert done["script_sha256"] == base.sha256_file(Path(dfa.__file__))
    assert set(done["outputs"]) == set(dfa.OUTPUT_FILES)
    for name, meta in done["outputs"].items():
        assert (out_dir / name).stat().st_size == meta["bytes"]
        assert base.sha256_file(out_dir / name) == meta["sha256"]
    assert all(item["ok"] is True for item in done["checks"])
    assert done["counts"]["tree_samples"] == 9
    assert done["counts"]["old_tree_samples"] == 6
    assert done["counts"]["added_samples"] == 3
    assert done["old_group"]["usable_sites"] == 28


def test_cli_preflight_uses_explicit_contract(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch, capsys: pytest.CaptureFixture[str]
) -> None:
    fixture = build_fixture(tmp_path)
    monkeypatch.setattr(dfa, "DEFAULT_EXPECTATIONS", EXPECTATIONS)
    code = dfa.main(
        [
            "--run-dir",
            str(fixture["run_dir"]),
            "--main-v1",
            str(fixture["main_v1"]),
            "--stage",
            "preflight",
        ]
    )
    assert code == 0
    payload = json.loads(capsys.readouterr().out)
    assert payload["stage"] == "preflight"
    assert payload["counts"]["tree_samples"] == 9
    assert not (fixture["d_dir"] / "fourdtv").exists()


def test_execute_refuses_existing_output(tmp_path: Path) -> None:
    fixture = build_fixture(tmp_path)
    out_dir = fixture["d_dir"] / "fourdtv"
    out_dir.mkdir(parents=True)
    sentinel = out_dir / "D.4dtv.fa"
    sentinel.write_text("SENTINEL\n", encoding="ascii")
    digest = base.sha256_file(sentinel)
    with pytest.raises(base.Refusal, match="not empty"):
        dfa.run_stage(
            fixture["run_dir"],
            fixture["main_v1"],
            execute=True,
            expectations=EXPECTATIONS,
        )
    assert sentinel.read_text(encoding="ascii") == "SENTINEL\n"
    assert base.sha256_file(sentinel) == digest
    assert not (out_dir / "done.json").exists()


def test_execute_refuses_all_n_added_sample(tmp_path: Path) -> None:
    fixture = build_fixture(tmp_path, all_n_sample="ADD_IN")
    with pytest.raises(base.Refusal, match="all-N"):
        dfa.run_stage(
            fixture["run_dir"],
            fixture["main_v1"],
            execute=True,
            expectations=EXPECTATIONS,
        )
    assert not (fixture["d_dir"] / "fourdtv").exists()


def test_execute_refuses_missing_tree_sample_in_main(tmp_path: Path) -> None:
    fixture = build_fixture(tmp_path, omit_main_sample="ADD_IN")
    with pytest.raises(base.Refusal, match="missing"):
        dfa.run_stage(
            fixture["run_dir"],
            fixture["main_v1"],
            execute=True,
            expectations=EXPECTATIONS,
        )
    assert not (fixture["d_dir"] / "fourdtv").exists()


def test_execute_refuses_bim_allele_mismatch(tmp_path: Path) -> None:
    fixture = build_fixture(tmp_path, bad_bim=(5, 0))
    with pytest.raises(base.Refusal, match="do not match"):
        dfa.run_stage(
            fixture["run_dir"],
            fixture["main_v1"],
            execute=True,
            expectations=EXPECTATIONS,
        )
    assert not (fixture["d_dir"] / "fourdtv").exists()


def test_execute_refuses_pvar_allele_mismatch(tmp_path: Path) -> None:
    fixture = build_fixture(tmp_path, bad_pvar=(5, 0))
    with pytest.raises(base.Refusal, match="not uniquely matched in main_v1 PVAR/BIM"):
        dfa.run_stage(
            fixture["run_dir"],
            fixture["main_v1"],
            execute=True,
            expectations=EXPECTATIONS,
        )
    assert not (fixture["d_dir"] / "fourdtv").exists()


def test_execute_refuses_changed_main_input(tmp_path: Path) -> None:
    fixture = build_fixture(tmp_path)
    main_v1 = fixture["main_v1"]
    target = main_v1 / "chr005.plink2.pvar"
    target.write_text("changed\n", encoding="utf-8")
    with pytest.raises(base.Refusal, match="input fingerprints"):
        dfa.run_stage(
            fixture["run_dir"],
            fixture["main_v1"],
            execute=True,
            expectations=EXPECTATIONS,
        )
    assert not (fixture["d_dir"] / "fourdtv").exists()
