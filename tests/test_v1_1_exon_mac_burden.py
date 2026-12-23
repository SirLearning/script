"""Tests for WAP exon MAC site filters and burden genotype changes."""

from __future__ import annotations

from pathlib import Path

import numpy as np
import pandas as pd

from genetics.genomics.variant.v1_1_exon_mac_burden import (
    OUTPUT_PREFIX,
    THRESHOLDS,
    _decode_packed_rows,
    run_aggregate,
    run_arm,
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

    # 00=hom A1 (ALT dosage 2), 10=het, 11=hom A2 (REF), 01=missing.
    codes = np.full((8, n_samples), 3, dtype=np.uint8)
    # v1: LoF G1, ALT=2 (two het); removed at MAC>=3.
    codes[0, [0, 1]] = 2
    # v2: LoF G1, ALT=3 (three het); kept at MAC>=3, removed at MAC>=4.
    codes[1, [2, 3, 4]] = 2
    # v3: LoF G2, ALT=5 (five het) plus two missing calls; kept through MAC>=5.
    codes[2, 0:5] = 2
    codes[2, 5:7] = 1
    # v4: protein G3, ALT=4 (two hom ALT); removed at MAC>=5.
    codes[3, [0, 1]] = 0
    # v5: protein G3, ALT=101 (101 het); kept at MAC>=100.
    codes[4, 2:103] = 2
    # v6: LoF G2, ALT is major (3980 ALT vs 6 REF), MAC=6; minor dose is REF.
    codes[5, :] = 0
    codes[5, [5, 6, 7]] = 3
    # v7: protein G4, all missing (AN=0, MAC=0).
    codes[6, :] = 1
    # v8: protein-altering with no valid gene; ALT=3, contributes only to site counts.
    codes[7, [0, 1, 2]] = 2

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
    # Deliberately reverse the annotation rows: the production v1_1_exon
    # variant_sets table is not in BED bim order, so the loader must rejoin by ID.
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
    return {
        "bed": bed,
        "bim": bim,
        "fam": fam,
        "keep": keep,
        "audit": audit,
        "variant_sets": variant_sets,
    }


def _pack_codes(codes: np.ndarray) -> np.ndarray:
    n_samples = codes.shape[1]
    n_bytes = (n_samples + 3) // 4
    packed = np.empty((codes.shape[0], n_bytes), dtype=np.uint8)
    for row_index, row in enumerate(codes):
        padded = np.zeros(n_bytes * 4, dtype=np.uint8)
        padded[:n_samples] = row
        four = padded.reshape(-1, 4)
        packed[row_index] = (
            four[:, 0]
            | (four[:, 1] << 2)
            | (four[:, 2] << 4)
            | (four[:, 3] << 6)
        ).astype(np.uint8)
    return packed


def test_decode_packed_rows_counts_missing_and_minor_orientation():
    codes = np.array(
        [
            [0, 0, 2, 2, 1, 3, 3, 3],
            [0, 0, 0, 0, 0, 3, 3, 3],
        ],
        dtype=np.uint8,
    )
    alt, called, mac, minor = _decode_packed_rows(_pack_codes(codes), 8)

    assert alt.tolist() == [6, 10]
    assert called.tolist() == [7, 8]
    assert mac.tolist() == [6, 6]
    assert minor.sum(axis=1).tolist() == [6, 6]
    assert minor[0, 4] == 0
    assert minor[1, 5:].tolist() == [2, 2, 2]


def test_arm_site_and_burden_threshold_changes(tmp_path: Path):
    inputs = _write_synthetic_inputs(tmp_path)
    out_dir = tmp_path / "arms" / "A"
    run_arm(
        arm="A",
        bed_path=inputs["bed"],
        bim_path=inputs["bim"],
        fam_path=inputs["fam"],
        keep_path=inputs["keep"],
        audit_path=inputs["audit"],
        variant_sets_path=inputs["variant_sets"],
        out_dir=out_dir,
    )
    lof = pd.read_csv(out_dir / f"{OUTPUT_PREFIX}.A.LoF.burden_change.tsv", sep="\t")
    protein = pd.read_csv(
        out_dir / f"{OUTPUT_PREFIX}.A.Protein_altering.burden_change.tsv", sep="\t"
    )
    lof = lof.set_index("threshold")
    protein = protein.set_index("threshold")

    assert lof.loc[0, "n_variants_all"] == 4
    assert lof.loc[0, "n_genes"] == 2
    assert lof.loc[0, "carrier_cells_baseline"] == 13
    assert lof.loc[0, "total_dosage_baseline"] == 16
    assert lof.loc[3, "n_variants_all"] == 3
    assert lof.loc[3, "carrier_cells_lost"] == 2
    assert lof.loc[3, "total_dosage_lost"] == 2
    assert lof.loc[3, "changed_count_cells"] == 2
    assert lof.loc[4, "n_variants_all"] == 2
    assert lof.loc[4, "carrier_cells_lost"] == 5
    assert lof.loc[5, "n_variants_all"] == 2
    assert lof.loc[6, "n_variants_all"] == 1
    assert lof.loc[6, "carrier_cells_lost"] == 10
    assert lof.loc[6, "total_dosage_lost"] == 10
    assert lof.loc[7, "n_variants_all"] == 0
    assert lof.loc[7, "carrier_cells_lost"] == 13
    assert lof.loc[100, "n_variants_all"] == 0

    assert protein.loc[0, "n_variants_all"] == 4
    assert protein.loc[0, "n_variants_gene"] == 3
    assert protein.loc[0, "n_genes"] == 2
    assert protein.loc[0, "carrier_cells_baseline"] == 103
    assert protein.loc[0, "total_dosage_baseline"] == 105
    assert protein.loc[3, "n_variants_all"] == 3
    assert protein.loc[3, "n_variants_gene"] == 2
    assert protein.loc[3, "carrier_cells_lost"] == 0
    assert protein.loc[4, "n_variants_all"] == 2
    assert protein.loc[4, "carrier_cells_lost"] == 0
    assert protein.loc[5, "n_variants_all"] == 1
    assert protein.loc[5, "carrier_cells_lost"] == 2
    assert protein.loc[5, "total_dosage_lost"] == 4
    assert protein.loc[5, "changed_count_cells"] == 2
    assert protein.loc[100, "n_variants_all"] == 1
    assert protein.loc[100, "carrier_cells_lost"] == 2

    hist = pd.read_csv(out_dir / f"{OUTPUT_PREFIX}.A.LoF.mac_histogram.tsv", sep="\t")
    assert hist["n_sites_all"].sum() == 4
    assert hist["n_sites_gene"].sum() == 4
    assert hist.loc[hist["mac"] == 2, "n_sites_all"].item() == 1
    assert hist.loc[hist["mac"] == 6, "n_sites_all"].item() == 1
    protein_hist = pd.read_csv(
        out_dir / f"{OUTPUT_PREFIX}.A.Protein_altering.mac_histogram.tsv", sep="\t"
    )
    assert protein_hist["n_sites_all"].sum() == 4
    assert protein_hist["n_sites_gene"].sum() == 3
    assert protein_hist.loc[protein_hist["mac"] == 0, "n_sites_all"].item() == 1
    assert protein_hist.loc[protein_hist["mac"] == 101, "n_sites_all"].item() == 1


def test_aggregation_plots_validation_and_no_pdf(tmp_path: Path):
    inputs = _write_synthetic_inputs(tmp_path)
    arms_root = tmp_path / "arms"
    for arm in ("A", "B", "D"):
        # Reuse the BED but give each arm its own output filename.
        arm_dir = arms_root / arm
        arm_dir.mkdir(parents=True, exist_ok=True)
        run_arm(
            arm=arm,
            bed_path=inputs["bed"],
            bim_path=inputs["bim"],
            fam_path=inputs["fam"],
            keep_path=inputs["keep"],
            audit_path=inputs["audit"],
            variant_sets_path=inputs["variant_sets"],
            out_dir=arm_dir,
        )
    final = tmp_path / "final"
    run_aggregate(
        str(arms_root / "*" / f"{OUTPUT_PREFIX}.*.tsv"),
        final,
    )
    tables = sorted(p.name for p in final.glob("*.tsv"))
    pngs = sorted(p.name for p in final.glob("*.png"))
    assert len(tables) == 6
    assert len(pngs) == 4
    assert not list(final.glob("*.pdf"))
    assert set(
        [
            f"{OUTPUT_PREFIX}.site_counts_by_threshold.tsv",
            f"{OUTPUT_PREFIX}.burden_change_summary.tsv",
            f"{OUTPUT_PREFIX}.mac_histogram.tsv",
            f"{OUTPUT_PREFIX}.mac_distribution_bins.tsv",
            f"{OUTPUT_PREFIX}.methods.tsv",
            f"{OUTPUT_PREFIX}.validation.tsv",
        ]
    ) == set(tables)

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

    lof_all = site_counts[
        (site_counts["group"] == "LoF")
        & (site_counts["arm"] == "All")
        & (site_counts["threshold"] == 3)
    ].iloc[0]
    assert lof_all["n_sites_all"] == 9
    assert lof_all["n_sites_gene"] == 9
    protein_all = site_counts[
        (site_counts["group"] == "Protein_altering")
        & (site_counts["arm"] == "All")
        & (site_counts["threshold"] == 3)
    ].iloc[0]
    assert protein_all["n_sites_all"] == 9

    lof_burden = burden[
        (burden["group"] == "LoF")
        & (burden["arm"] == "All")
        & (burden["threshold"] == 0)
    ].iloc[0]
    assert lof_burden["carrier_cells_baseline"] == 39
    assert lof_burden["total_dosage_baseline"] == 48
    protein_burden = burden[
        (burden["group"] == "Protein_altering")
        & (burden["arm"] == "All")
        & (burden["threshold"] == 0)
    ].iloc[0]
    assert protein_burden["carrier_cells_baseline"] == 309
    assert protein_burden["total_dosage_baseline"] == 315

    methods = pd.read_csv(final / f"{OUTPUT_PREFIX}.methods.tsv", sep="\t")
    assert any("PNG plots only" in str(value) for value in methods["value"])
