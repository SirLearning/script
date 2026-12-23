"""Per-site missing rate after removing ploidy-absent samples."""

from pathlib import Path

import numpy as np
import pandas as pd

from genetics.germplasm.sample.study_anno import (
    load_germplasm_study_table,
    ploidy_absent_samples,
    subgenome_status,
)
from genetics.genomics.variant.miss import compare_variant_missing


def _write_study_json(path: Path, records: list[dict]) -> None:
    path.write_text(
        '{"count": %d, "attribute": "evolution_classified", "germplasms": %s}'
        % (len(records), __import__("json").dumps(records)),
        encoding="utf-8",
    )


def _record(sample: str, ploidy: str) -> dict:
    return {
        "merged_taxon": sample,
        "ploidy_group": ploidy,
        "population": "VMap3",
        "bam_count": 1,
        "studies": [
            {
                "study_id": "id-VMap3",
                "study_name": "VMap3 (omics)",
                "study_code": "VMap3",
                "study_type": "omics",
            }
        ],
        "germplasm": {
            "attribute_values": [
                {"attribute_name": "evolution_classified", "value": "corrected " + ploidy}
            ]
        },
    }


def test_subgenome_status_rejects_every_absent_combination():
    cases = {
        ("AA", "A"): "present",
        ("AA", "B"): "absent_by_ploidy",
        ("AABB", "B"): "present",
        ("AABB", "D"): "absent_by_ploidy",
        ("AABBDD", "D"): "present",
        ("DD", "A"): "absent_by_ploidy",
        ("DD", "D"): "present",
        ("AABBDD", "Others"): "not_applicable",
        ("", "A"): "unknown_ploidy",
    }
    for (ploidy, sub), expected in cases.items():
        assert subgenome_status(ploidy, sub) == expected, (ploidy, sub)


def test_ploidy_absent_samples_picks_the_missing_subgenome(tmp_path: Path):
    study_json = tmp_path / "anno.json"
    _write_study_json(
        study_json,
        [
            _record("HEX1", "AABBDD"),
            _record("TET1", "AABB"),
            _record("DIP1", "AA"),
            _record("AEG1", "DD"),
        ],
    )
    table = load_germplasm_study_table(study_json)
    samples = ["HEX1", "TET1", "DIP1", "AEG1"]
    assert ploidy_absent_samples(table, "A", samples) == ["AEG1"]
    assert ploidy_absent_samples(table, "B", samples) == ["AEG1", "DIP1"]
    assert ploidy_absent_samples(table, "D", samples) == ["DIP1", "TET1"]
    assert ploidy_absent_samples(table, "Others", samples) == []


def test_samples_with_ploidy_drops_a_group_from_every_panel(tmp_path: Path):
    """The whole-panel drop (release_v4_drop_ploidies=AA) is not subgenome-scoped."""
    from genetics.germplasm.sample.study_anno import samples_with_ploidy

    study_json = tmp_path / "anno.json"
    _write_study_json(
        study_json,
        [
            _record("HEX1", "AABBDD"),
            _record("TET1", "AABB"),
            _record("DIP1", "AA"),
            _record("DIP2", "AA"),
            _record("AEG1", "DD"),
        ],
    )
    table = load_germplasm_study_table(study_json)
    panel = ["HEX1", "TET1", "DIP1", "DIP2", "AEG1"]
    assert samples_with_ploidy(table, ["AA"], panel) == ["DIP1", "DIP2"]
    assert samples_with_ploidy(table, ["aa"], panel) == ["DIP1", "DIP2"]
    assert samples_with_ploidy(table, ["AA", "DD"], panel) == ["AEG1", "DIP1", "DIP2"]
    assert samples_with_ploidy(table, [], panel) == []
    # Samples outside the panel are never returned.
    assert samples_with_ploidy(table, ["AA"], ["HEX1"]) == []


def test_compare_variant_missing_reports_delta_and_panels(tmp_path: Path):
    before = tmp_path / "before.vmiss"
    after = tmp_path / "after.vmiss"
    header = "#CHROM\tID\tMISSING_CT\tOBS_CT\tF_MISS\n"
    # 10 sites: 6 at 0.2, 2 at 0.55, 2 at 0.7 before; dropping the missing samples
    # moves the 0.7 sites below 0.6.
    before.write_text(
        header
        + "".join(f"0\t0-{i}\t{int(r * 100)}\t100\t{r}\n" for i, r in enumerate(
            [0.2] * 6 + [0.55] * 2 + [0.7] * 2
        )),
        encoding="utf-8",
    )
    after.write_text(
        header
        + "".join(f"0\t0-{i}\t{int(r * 100)}\t100\t{r}\n" for i, r in enumerate(
            [0.2] * 6 + [0.55] * 2 + [0.5] * 2
        )),
        encoding="utf-8",
    )

    prefix = str(tmp_path / "cmp")
    stats = compare_variant_missing(
        [("all_samples", str(before)), ("ploidy_clean", str(after))],
        prefix,
        thresholds=(0.5, 0.6, 0.8),
    )
    assert stats is not None and len(stats) == 2

    th = pd.read_csv(f"{prefix}.th.tsv", sep="\t").set_index("Dataset")
    assert int(th.loc["all_samples", "n_gt_0.6"]) == 2
    assert int(th.loc["ploidy_clean", "n_gt_0.6"]) == 0

    info = pd.read_csv(f"{prefix}.info.tsv", sep="\t")
    row = info[(info["Dataset"] == "ploidy_clean") & (info["threshold"] == 0.6)].iloc[0]
    assert int(row["n_gt"]) == 0
    assert np.isclose(row["delta_frac_vs_first"], -0.2)
    assert (tmp_path / "cmp.ecdf.png").exists()
    assert (tmp_path / "cmp.dist.png").exists()
