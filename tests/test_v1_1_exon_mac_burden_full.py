"""Tests for full-sample v1_1_exon MAC filters and WAP burden changes."""

from __future__ import annotations

from pathlib import Path

import numpy as np
import pandas as pd

from genetics.genomics.variant.v1_1_exon_mac_burden_full import (
    OUTPUT_PREFIX,
    THRESHOLDS,
    _read_full_mac_counts,
    run_aggregate,
    run_arm_full,
    write_selected_ids,
)


def _write_synthetic_inputs(root: Path) -> dict[str, Path]:
    n_samples = 1993
    sample_ids = [f"S{i:04d}" for i in range(n_samples)]
    keep = root / "assoc.common.keep"
    fam = root / "A.analysis.fam"
    keep.write_text("#IID\n" + "\n".join(sample_ids) + "\n")
    fam.write_text(
        "".join(f"{sid} {sid} 0 0 0 -9\n" for sid in sample_ids),
        encoding="utf-8",
    )

    # WAP BED genotypes (00=hom A1 ALT, 10=het, 11=hom A2 REF, 01=missing).
    codes = np.full((8, n_samples), 3, dtype=np.uint8)
    codes[0, [0, 1]] = 2              # v1 LoF G1; WAP ALT=2, full MAC=10
    codes[1, [2, 3, 4]] = 2           # v2 LoF G1; WAP ALT=3, full MAC=3
    codes[2, 0:5] = 2                 # v3 LoF G2; WAP ALT=5, full MAC=5
    codes[2, 5:7] = 1
    codes[3, [0, 1]] = 0              # v4 protein G3; WAP ALT=4, full MAC=4
    codes[4, 2:103] = 2               # v5 protein G3; WAP ALT=101, full MAC=101
    codes[5, :] = 0                   # v6 LoF G2; WAP ALT major, full MAC=6
    codes[5, [5, 6, 7]] = 3
    codes[6, :] = 1                   # v7 protein G4; all missing
    codes[7, [0, 1, 2]] = 2           # v8 protein no gene; WAP ALT=3

    n_bytes = (n_samples + 3) // 4
    bed = root / "A.analysis.bed"
    with bed.open("wb") as handle:
        handle.write(bytes([0x6C, 0x1B, 0x01]))
        for row in codes:
            padded = np.zeros(n_bytes * 4, dtype=np.uint8)
            padded[:n_samples] = row
            four = padded.reshape(-1, 4)
            packed = (
                four[:, 0]
                | (four[:, 1] << 2)
                | (four[:, 2] << 4)
                | (four[:, 3] << 6)
            ).astype(np.uint8)
            handle.write(packed.tobytes())

    ids = [f"1-{1000 + i}" for i in range(8)]
    bim = root / "A.analysis.bim"
    bim.write_text(
        "".join(f"chr1A {vid} 0 {1000 + i} C A\n" for i, vid in enumerate(ids)),
        encoding="utf-8",
    )
    audit = root / "A.bed.audit.tsv"
    pd.DataFrame(
        [
            {
                "samples": n_samples,
                "variants": 8,
                "A1_equals_ALT": 8,
                "hardcall_differences": 0,
            }
        ]
    ).to_csv(audit, sep="\t", index=False)
    variant_sets = root / "A.variant_sets.tsv"
    pd.DataFrame(
        {
            "ID": ids,
            "coding_mask": [
                "plof_high",
                "plof_high",
                "plof_high",
                "protein_altering",
                "protein_altering",
                "plof_high",
                "protein_altering",
                "protein_altering",
            ],
            "Gene": ["G1", "G1", "G2", "G3", "G3", "G2", "G4", "."],
        }
    ).iloc[::-1].to_csv(variant_sets, sep="\t", index=False)

    # Full pfile sample count used by the production v1_1_exon A/B arms.
    full_psam = root / "A_test.plink2.psam"
    full_psam.write_text(
        "#IID\tSEX\n" + "".join(f"F{i:05d}\tNA\n" for i in range(5470)),
        encoding="utf-8",
    )
    d_full_psam = root / "D_test.plink2.psam"
    d_full_psam.write_text(
        "#IID\tSEX\n" + "".join(f"F{i:05d}\tNA\n" for i in range(5270)),
        encoding="utf-8",
    )
    full_counts = root / "A.full_counts.acount"
    full_alt = [10, 3, 5, 4, 101, 6, 0, 3]
    for path, obs in (
        (full_counts, 10940),
        (root / "D.full_counts.acount", 10540),
    ):
        pd.DataFrame(
            {
                "#CHROM": ["chr1A"] * 8,
                "ID": ids,
                "REF": ["C"] * 8,
                "ALT": ["A"] * 8,
                "ALT_CTS": full_alt,
                "OBS_CT": [obs] * 8,
            }
        ).to_csv(path, sep="\t", index=False)

    return {
        "bed": bed,
        "bim": bim,
        "fam": fam,
        "keep": keep,
        "audit": audit,
        "variant_sets": variant_sets,
        "full_counts": full_counts,
        "full_psam": full_psam,
        "D_full_counts": root / "D.full_counts.acount",
        "D_full_psam": d_full_psam,
    }


def _run_arm(inputs: dict[str, Path], out_dir: Path, arm: str = "A") -> None:
    run_arm_full(
        arm=arm,
        pgen_path=out_dir / f"{arm}.pgen",
        pvar_path=out_dir / f"{arm}.pvar",
        psam_path=inputs["D_full_psam"] if arm == "D" else inputs["full_psam"],
        bed_path=inputs["bed"],
        bim_path=inputs["bim"],
        fam_path=inputs["fam"],
        keep_path=inputs["keep"],
        audit_path=inputs["audit"],
        variant_sets_path=inputs["variant_sets"],
        full_counts_path=inputs["D_full_counts"] if arm == "D" else inputs["full_counts"],
        out_dir=out_dir,
    )


def test_full_mac_is_not_wap_mac(tmp_path: Path):
    inputs = _write_synthetic_inputs(tmp_path)
    out_dir = tmp_path / "arms" / "A"
    _run_arm(inputs, out_dir)
    lof = pd.read_csv(
        out_dir / f"{OUTPUT_PREFIX}.A.LoF.burden_change.tsv", sep="\t"
    ).set_index("threshold")
    protein = pd.read_csv(
        out_dir / f"{OUTPUT_PREFIX}.A.Protein_altering.burden_change.tsv", sep="\t"
    ).set_index("threshold")

    # v1 has WAP MAC=2 but full-sample MAC=10; it therefore remains at MAC>=3.
    assert lof.loc[3, "n_variants_all"] == 4
    assert lof.loc[3, "carrier_cells_lost"] == 0
    assert lof.loc[3, "total_dosage_lost"] == 0
    assert lof.loc[3, "changed_count_cells"] == 0
    assert lof.loc[4, "n_variants_all"] == 3
    assert lof.loc[4, "carrier_cells_lost"] == 3
    assert lof.loc[4, "total_dosage_lost"] == 3
    assert lof.loc[6, "n_variants_all"] == 2
    assert lof.loc[6, "carrier_cells_lost"] == 8
    assert lof.loc[7, "n_variants_all"] == 1
    assert lof.loc[11, "n_variants_all"] == 0
    assert lof.loc[11, "carrier_cells_lost"] == 13
    assert lof.loc[11, "total_dosage_lost"] == 16

    # v8 has no valid gene; v7 has full MAC=0; v4 is removed at MAC>=5.
    assert protein.loc[0, "n_variants_all"] == 4
    assert protein.loc[0, "n_variants_gene"] == 3
    assert protein.loc[0, "carrier_cells_baseline"] == 103
    assert protein.loc[0, "total_dosage_baseline"] == 105
    assert protein.loc[3, "n_variants_all"] == 3
    assert protein.loc[3, "n_variants_gene"] == 2
    assert protein.loc[3, "carrier_cells_lost"] == 0
    assert protein.loc[4, "n_variants_all"] == 2
    assert protein.loc[5, "n_variants_all"] == 1
    assert protein.loc[5, "carrier_cells_lost"] == 2
    assert protein.loc[5, "total_dosage_lost"] == 4
    assert protein.loc[100, "n_variants_all"] == 1
    assert protein.loc[100, "carrier_cells_lost"] == 2

    hist = pd.read_csv(out_dir / f"{OUTPUT_PREFIX}.A.LoF.mac_histogram.tsv", sep="\t")
    assert hist["n_sites_all"].sum() == 4
    assert hist.loc[hist["mac"] == 10, "n_sites_all"].item() == 1


def test_counts_definition_and_selected_ids(tmp_path: Path):
    counts_path = tmp_path / "counts.acount"
    pd.DataFrame(
        {
            "#CHROM": ["chr1A", "chr1A", "chr1A"],
            "ID": ["v1", "v2", "v3"],
            "REF": ["A", "A", "A"],
            "ALT": ["C", "C", "C"],
            "ALT_CTS": [6, 0, 16],
            "OBS_CT": [20, 20, 20],
        }
    ).to_csv(counts_path, sep="\t", index=False)
    counts = _read_full_mac_counts(counts_path).set_index("ID")
    assert counts.loc["v1", "MAC"] == 6
    assert counts.loc["v2", "MAC"] == 0
    assert counts.loc["v3", "REF_CTS"] == 4
    assert counts.loc["v3", "MAC"] == 4

    variant_sets = tmp_path / "sets.tsv"
    pd.DataFrame(
        {
            "ID": ["a", "b", "c", "d"],
            "coding_mask": ["plof_high", "protein_altering", "other", "protein_altering"],
        }
    ).to_csv(variant_sets, sep="\t", index=False)
    out = tmp_path / "ids.txt"
    assert write_selected_ids(variant_sets, out) == 3
    assert out.read_text().split() == ["a", "b", "d"]


def test_aggregation_validation_and_no_pdf(tmp_path: Path):
    inputs = _write_synthetic_inputs(tmp_path)
    arms_root = tmp_path / "arms"
    for arm in ("A", "B", "D"):
        _run_arm(inputs, arms_root / arm, arm)
    final = tmp_path / "final"
    run_aggregate(str(arms_root / "*" / f"{OUTPUT_PREFIX}.*.tsv"), final)

    tables = sorted(p.name for p in final.glob("*.tsv"))
    pngs = sorted(p.name for p in final.glob("*.png"))
    assert len(tables) == 6
    assert len(pngs) == 4
    assert not list(final.glob("*.pdf"))
    validation = pd.read_csv(final / f"{OUTPUT_PREFIX}.validation.tsv", sep="\t")
    assert validation["pass"].all()

    site_counts = pd.read_csv(
        final / f"{OUTPUT_PREFIX}.site_counts_by_threshold.tsv", sep="\t"
    )
    burden = pd.read_csv(
        final / f"{OUTPUT_PREFIX}.burden_change_summary.tsv", sep="\t"
    )
    assert set(site_counts["threshold"]) == {0, *THRESHOLDS}
    assert set(burden["threshold"]) == {0, *THRESHOLDS}

    lof_sites_t3 = site_counts[
        (site_counts["group"] == "LoF")
        & (site_counts["arm"] == "All")
        & (site_counts["threshold"] == 3)
    ].iloc[0]
    assert lof_sites_t3["n_sites_all"] == 12
    protein_sites_t3 = site_counts[
        (site_counts["group"] == "Protein_altering")
        & (site_counts["arm"] == "All")
        & (site_counts["threshold"] == 3)
    ].iloc[0]
    assert protein_sites_t3["n_sites_all"] == 9

    lof_baseline = burden[
        (burden["group"] == "LoF")
        & (burden["arm"] == "All")
        & (burden["threshold"] == 0)
    ].iloc[0]
    assert lof_baseline["carrier_cells_baseline"] == 39
    assert lof_baseline["total_dosage_baseline"] == 48
    lof_t3 = burden[
        (burden["group"] == "LoF")
        & (burden["arm"] == "All")
        & (burden["threshold"] == 3)
    ].iloc[0]
    assert lof_t3["carrier_cells_lost"] == 0
    assert lof_t3["total_dosage_lost"] == 0

    protein_baseline = burden[
        (burden["group"] == "Protein_altering")
        & (burden["arm"] == "All")
        & (burden["threshold"] == 0)
    ].iloc[0]
    assert protein_baseline["carrier_cells_baseline"] == 309
    assert protein_baseline["total_dosage_baseline"] == 315

    methods = pd.read_csv(final / f"{OUTPUT_PREFIX}.methods.tsv", sep="\t")
    assert any("all samples in each arm full v1_1_exon pfile" in str(v) for v in methods["value"])
    assert any("PNG plots only" in str(v) for v in methods["value"])
