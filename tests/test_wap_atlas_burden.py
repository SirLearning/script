"""Contract tests for the WAPAtlas gene-burden correlation producer."""

from __future__ import annotations

import importlib.util
import math
import struct
from pathlib import Path

import numpy as np
import pandas as pd
import pytest


REPO_ROOT = Path(__file__).resolve().parents[1]
MODULE_PATH = REPO_ROOT / "scripts" / "wap_atlas_burden.py"
SPEC = importlib.util.spec_from_file_location("wap_atlas_burden", MODULE_PATH)
assert SPEC is not None and SPEC.loader is not None
BURDEN = importlib.util.module_from_spec(SPEC)
SPEC.loader.exec_module(BURDEN)


def _dose_to_code(value):
    if value is None:
        return 1
    if isinstance(value, float) and math.isnan(value):
        return 1
    if int(value) == 2:
        return 0
    if int(value) == 1:
        return 2
    if int(value) == 0:
        return 3
    raise ValueError(f"Unexpected dosage {value!r}")


def _write_bed(path, dosages):
    n_variants = len(dosages)
    n_samples = len(dosages[0]) if n_variants else 0
    width = (n_samples + 3) // 4
    payload = bytearray(b"\x6c\x1b\x01")
    for index in range(n_variants):
        codes = [_dose_to_code(value) for value in dosages[index]]
        for byte_index in range(width):
            value = 0
            for j in range(4):
                sample_index = byte_index * 4 + j
                if sample_index < n_samples:
                    value |= codes[sample_index] << (2 * j)
            payload.append(value)
    Path(path).write_bytes(bytes(payload))


def _write_dataset(
    root: Path,
    variants,
    samples,
    traits,
    exclude_ids=(),
    panel="A",
    set_rows=None,
):
    root = Path(root)
    root.mkdir(parents=True, exist_ok=True)
    n_samples = len(samples)
    for variant in variants:
        if "dosages" not in variant:
            variant["dosages"] = [0] * n_samples
        if "chrom" not in variant:
            variant["chrom"] = "chr1A"
        if "ref" not in variant:
            variant["ref"] = "A"
        if "alt" not in variant:
            variant["alt"] = "G"
        if "a1" not in variant:
            variant["a1"] = "G"
        if "a2" not in variant:
            variant["a2"] = "A"
        if "flag_plof" not in variant:
            variant["flag_plof"] = "False"
        if "flag_protein" not in variant:
            variant["flag_protein"] = "False"

    path_bed = root / f"{panel}.analysis.bed"
    path_bim = root / f"{panel}.analysis.bim"
    path_fam = root / f"{panel}.analysis.fam"
    path_sets = root / f"{panel}.variant_sets.tsv"
    path_wap = root / f"{panel}.assoc.acount"
    path_wgs = root / f"{panel}.wgs_core.acount"
    path_pheno = root / f"{panel}.pheno.tsv"
    path_pca = root / f"{panel}.pca.eigenvec"
    path_exclude = root / "exclude.tsv"

    _write_bed(path_bed, [variant["dosages"] for variant in variants])
    with path_bim.open("w", encoding="utf-8") as handle:
        for variant in variants:
            handle.write(
                f"{variant['chrom']}\t{variant['id']}\t0\t{variant['position']}\t"
                f"{variant['a1']}\t{variant['a2']}\n"
            )
    with path_fam.open("w", encoding="utf-8") as handle:
        for sample in samples:
            handle.write(f"0\t{sample}\t0\t0\t0\t-9\n")
    with path_sets.open("w", encoding="utf-8") as handle:
        handle.write(
            "ID\tGene\tcoding_mask\tset_plof_rare_wap\t"
            "set_protein_altering_rare_both\n"
        )
        rows = variants if set_rows is None else set_rows
        for variant in rows:
            handle.write(
                f"{variant['id']}\t{variant['gene']}\t{variant['coding_mask']}\t"
                f"{variant['flag_plof']}\t{variant['flag_protein']}\n"
            )
    with path_wap.open("w", encoding="utf-8") as handle:
        handle.write("#CHROM\tID\tREF\tALT\tALT_CTS\tOBS_CT\n")
        for variant in variants:
            handle.write(
                f"{variant['chrom']}\t{variant['id']}\t{variant['ref']}\t"
                f"{variant['alt']}\t{variant['wap_ac']}\t{variant['wap_an']}\n"
            )
    with path_wgs.open("w", encoding="utf-8") as handle:
        handle.write("#CHROM\tID\tREF\tALT\tALT_CTS\tOBS_CT\n")
        for variant in variants:
            handle.write(
                f"{variant['chrom']}\t{variant['id']}\t{variant['ref']}\t"
                f"{variant['alt']}\t{variant['wgs_ac']}\t{variant['wgs_an']}\n"
            )
    with path_pheno.open("w", encoding="utf-8") as handle:
        handle.write("IID\t" + "\t".join(traits.keys()) + "\n")
        for index, sample in enumerate(samples):
            values = []
            for values_all in traits.values():
                value = values_all[index]
                if value is None or (
                    isinstance(value, float) and math.isnan(value)
                ):
                    values.append("NA")
                else:
                    values.append(str(value))
            handle.write(sample + "\t" + "\t".join(values) + "\n")
    with path_pca.open("w", encoding="utf-8") as handle:
        handle.write("#IID\t" + "\t".join(f"PC{i}" for i in range(1, 11)) + "\n")
        for index, sample in enumerate(samples):
            values = " ".join(
                f"{0.01 * (index + 1) * (pc + 1):.6f}" for pc in range(10)
            )
            handle.write(sample + "\t" + values.replace(" ", "\t") + "\n")
    with path_exclude.open("w", encoding="utf-8") as handle:
        handle.write("file\tID\tgene\tconsequence\tcodons\n")
        for identifier in exclude_ids:
            handle.write(f"test\t{identifier}\tG\tx\tAAA\n")

    return {
        "bed": path_bed,
        "bim": path_bim,
        "fam": path_fam,
        "sets": path_sets,
        "wap": path_wap,
        "wgs": path_wgs,
        "pheno": path_pheno,
        "pca": path_pca,
        "exclude": path_exclude,
    }


def _read_bc(path):
    with Path(path).open("rb") as handle:
        n_genes = struct.unpack("<I", handle.read(4))[0]
        anchors = np.frombuffer(handle.read(4 * n_genes), dtype="<u4")
        offsets = np.frombuffer(
            handle.read(8 * (n_genes + 1)), dtype="<f8"
        )
        values = np.frombuffer(handle.read(), dtype=np.uint8)
    return n_genes, anchors, offsets, values


def test_selection_reproduces_52_contract(tmp_path):
    samples = ["S1", "S2", "S3", "S4"]
    variants = [
        {
            "id": "v1",
            "position": 100,
            "gene": "G1",
            "coding_mask": "plof_high",
            "wap_ac": 1,
            "wap_an": 1000,
            "wgs_ac": 1,
            "wgs_an": 1000,
            "flag_plof": "False",
            "flag_protein": "True",
        },
        {
            "id": "v2",
            "position": 200,
            "gene": "G1",
            "coding_mask": "protein_altering",
            "wap_ac": 1,
            "wap_an": 1000,
            "wgs_ac": 500,
            "wgs_an": 1000,
            "flag_plof": "False",
            "flag_protein": "True",
        },
        {
            "id": "v3",
            "position": 300,
            "gene": "-",
            "coding_mask": "mis_consensus",
            "wap_ac": 1,
            "wap_an": 1000,
            "wgs_ac": 1,
            "wgs_an": 1000,
            "flag_plof": "False",
            "flag_protein": "True",
        },
        {
            "id": "v4",
            "position": 400,
            "gene": "G2",
            "coding_mask": "plof_high",
            "wap_ac": 0,
            "wap_an": 0,
            "wgs_ac": 1,
            "wgs_an": 1000,
            "flag_plof": "False",
            "flag_protein": "False",
        },
        {
            "id": "v5",
            "position": 500,
            "gene": "G2",
            "coding_mask": "plof_high",
            "wap_ac": 20,
            "wap_an": 1000,
            "wgs_ac": 1,
            "wgs_an": 1000,
            "flag_plof": "False",
            "flag_protein": "False",
        },
        {
            "id": "v6",
            "position": 600,
            "gene": "G2",
            "coding_mask": "plof_high",
            "wap_ac": 991,
            "wap_an": 1001,
            "wgs_ac": 991,
            "wgs_an": 1001,
            "flag_plof": "True",
            "flag_protein": "True",
        },
        {
            "id": "v7",
            "position": 700,
            "gene": "G2",
            "coding_mask": "plof_high",
            "wap_ac": 1,
            "wap_an": 1000,
            "wgs_ac": 1,
            "wgs_an": 1000,
            "flag_plof": "True",
            "flag_protein": "True",
        },
        {
            "id": "v8",
            "position": 800,
            "gene": "G1",
            "coding_mask": "other",
            "wap_ac": 1,
            "wap_an": 1000,
            "wgs_ac": 1,
            "wgs_an": 1000,
            "flag_plof": "False",
            "flag_protein": "False",
        },
        {
            "id": "v9",
            "position": 900,
            "gene": "G1",
            "coding_mask": "mis_severe",
            "wap_ac": 1,
            "wap_an": 1000,
            "wgs_ac": 0,
            "wgs_an": 0,
            "flag_plof": "False",
            "flag_protein": "False",
        },
        {
            "id": "v10",
            "position": 1000,
            "gene": "G3",
            "coding_mask": "protein_altering",
            "wap_ac": 1,
            "wap_an": 1000,
            "wgs_ac": 1,
            "wgs_an": 1000,
            "flag_plof": "False",
            "flag_protein": "True",
        },
        {
            "id": "v11",
            "position": 1100,
            "gene": "G4",
            "coding_mask": "protein_altering",
            "wap_ac": 1,
            "wap_an": 1000,
            "wgs_ac": 1,
            "wgs_an": 1000,
            "a1": "A",
            "a2": "G",
            "flag_plof": "False",
            "flag_protein": "True",
        },
        {
            "id": "v12",
            "position": 1200,
            "gene": "G2",
            "coding_mask": "plof_high",
            "wap_ac": 0,
            "wap_an": 1000,
            "wgs_ac": 1,
            "wgs_an": 1000,
            "flag_plof": "False",
            "flag_protein": "False",
        },
    ]
    paths = _write_dataset(
        tmp_path,
        variants,
        samples,
        {"T": [1, 2, 3, 4]},
        exclude_ids=["v7"],
    )
    selected, audit = BURDEN.select_panel_variants(
        paths["bim"],
        paths["sets"],
        paths["wap"],
        paths["wgs"],
        paths["exclude"],
    )

    rows = selected.sort_values("bed_index")[
        ["id", "gene", "position", "bed_index", "flip", "plof", "protein"]
    ].to_dict("records")
    assert [
        (row["id"], row["gene"], row["position"], row["bed_index"], row["flip"], row["plof"], row["protein"])
        for row in rows
    ] == [
        ("v1", "G1", 100, 0, False, True, True),
        ("v6", "G2", 600, 5, True, True, True),
        ("v10", "G3", 1000, 9, False, False, True),
        ("v11", "G4", 1100, 10, True, False, True),
    ]
    assert audit["selected"] == 11
    assert audit["missing_gene"] == 1
    assert audit["missing_wap"] == 1
    assert audit["missing_wgs"] == 1
    assert audit["monomorphic_wap"] == 1
    assert audit["maf_at_least_1pct"] == 1
    assert audit["prior_plof_disagreements"] == 1
    assert audit["prior_protein_disagreements"] == 1
    assert audit["ambiguous_coding_candidates"] == 1
    assert audit["ambiguous_plof_removed"] == 1
    assert audit["ambiguous_protein_removed"] == 1
    assert audit["plof_eligible"] == 2
    assert audit["protein_eligible"] == 4
    assert audit["eligible"] == 4
    assert audit["total_genes"] == 4


def test_multigene_id_with_real_flags_keeps_per_mask_membership(tmp_path):
    samples = ["S1", "S2", "S3", "S4"]
    variant = {
        "id": "v1",
        "position": 100,
        "dosages": [0, 1, 2, 0],
        "wap_ac": 1,
        "wap_an": 1000,
        "wgs_ac": 1,
        "wgs_an": 1000,
    }
    paths = _write_dataset(
        tmp_path,
        [variant],
        samples,
        {"T": [1, 2, 3, 4]},
        set_rows=[
            {
                "id": "v1",
                "gene": "G1",
                "coding_mask": "plof_high",
                "flag_plof": "True",
                "flag_protein": "True",
            },
            {
                "id": "v1",
                "gene": "G2",
                "coding_mask": "protein_altering",
                "flag_plof": "False",
                "flag_protein": "True",
            },
        ],
    )
    out_dir = tmp_path / "out"
    audit_dir = tmp_path / "audit"
    summary = BURDEN.run_panel(
        "A",
        bed_path=paths["bed"],
        bim_path=paths["bim"],
        fam_path=paths["fam"],
        sets_path=paths["sets"],
        wap_counts_path=paths["wap"],
        wgs_counts_path=paths["wgs"],
        phenotype_path=paths["pheno"],
        pca_path=paths["pca"],
        exclude_path=paths["exclude"],
        out_dir=out_dir,
        audit_dir=audit_dir,
        chromosomes=["chr1A"],
        expected_ns=["4"],
    )

    assert summary["selection"]["selected"] == 2
    assert summary["selection"]["eligible"] == 2
    assert summary["selection"]["plof_eligible"] == 1
    assert summary["selection"]["protein_eligible"] == 2
    assert summary["selection"]["total_genes"] == 2
    assert summary["selection"]["prior_plof_disagreements"] == 0
    assert summary["selection"]["prior_protein_disagreements"] == 0

    plof_genes = pd.read_csv(out_dir / "chr1A.plof.4.genes.tsv", sep="\t")
    assert plof_genes.to_dict("records") == [{"gene": "G1", "position": 100}]
    protein_genes = pd.read_csv(
        out_dir / "chr1A.protein.4.genes.tsv", sep="\t"
    )
    assert protein_genes.to_dict("records") == [
        {"gene": "G1", "position": 100},
        {"gene": "G2", "position": 100},
    ]

    n_genes, anchors, offsets, values = _read_bc(
        out_dir / "chr1A.plof.4.bc"
    )
    assert n_genes == 1
    assert anchors.tolist() == [100]
    assert offsets.tolist() == [0, 0]
    assert values.tolist() == []
    n_genes, anchors, offsets, values = _read_bc(
        out_dir / "chr1A.protein.4.bc"
    )
    assert n_genes == 2
    assert anchors.tolist() == [100, 100]
    assert offsets.tolist() == [0, 1, 1]
    assert values.tolist() == [254]

    protein_audit = pd.read_csv(
        audit_dir / "chr1A.protein.4.audit.tsv", sep="\t"
    ).set_index("gene")
    assert sorted(protein_audit.index.tolist()) == ["G1", "G2"]
    for gene in ("G1", "G2"):
        assert protein_audit.loc[gene, "n_variants_input"] == 1
        assert protein_audit.loc[gene, "n_variants_tested"] == 1
        assert protein_audit.loc[gene, "n_carriers"] == 2
    plof_audit = pd.read_csv(
        audit_dir / "chr1A.plof.4.audit.tsv", sep="\t"
    ).set_index("gene")
    assert plof_audit.index.tolist() == ["G1"]


def test_duplicate_id_gene_pair_is_rejected(tmp_path):
    samples = ["S1", "S2"]
    variant = {
        "id": "v1",
        "position": 100,
        "wap_ac": 1,
        "wap_an": 1000,
        "wgs_ac": 1,
        "wgs_an": 1000,
    }
    duplicate_row = {
        "id": "v1",
        "gene": "G1",
        "coding_mask": "plof_high",
        "flag_plof": "True",
        "flag_protein": "True",
    }
    paths = _write_dataset(
        tmp_path,
        [variant],
        samples,
        {"T": [1, 2]},
        set_rows=[duplicate_row, dict(duplicate_row)],
    )
    with pytest.raises(ValueError, match=r"Duplicate set \(ID, Gene\) pairs"):
        BURDEN.select_panel_variants(
            paths["bim"],
            paths["sets"],
            paths["wap"],
            paths["wgs"],
            paths["exclude"],
        )


def test_trait_complete_case_subsets_group_by_complete_case_samples(tmp_path):
    samples = ["S1", "S2", "S3", "S4", "S5"]
    paths = _write_dataset(
        tmp_path,
        [
            {
                "id": "v1",
                "position": 100,
                "gene": "G1",
                "coding_mask": "plof_high",
                "wap_ac": 1,
                "wap_an": 1000,
                "wgs_ac": 1,
                "wgs_an": 1000,
            }
        ],
        samples,
        {
            "T_all": [1, 2, 3, 4, 5],
            "T_three": [1, 2, 3, None, None],
        },
    )
    subsets = BURDEN.trait_complete_case_subsets(
        samples, paths["pheno"], paths["pca"], expected_ns=["5", "3"]
    )
    assert [(item["label"], item["sample_indices"].tolist(), item["traits"]) for item in subsets] == [
        ("5", [0, 1, 2, 3, 4], ["T_all"]),
        ("3", [0, 1, 2], ["T_three"]),
    ]
    with pytest.raises(ValueError):
        BURDEN.trait_complete_case_subsets(
            samples, paths["pheno"], paths["pca"], expected_ns=["4"]
        )


def _reference_gene_burdens(variants, mask, sample_indices):
    by_gene = {}
    for variant in variants:
        wap_minor = min(variant["wap_ac"], variant["wap_an"] - variant["wap_ac"])
        wgs_minor = min(variant["wgs_ac"], variant["wgs_an"] - variant["wgs_ac"])
        wap_rare = (
            variant["wap_an"] > 0
            and wap_minor > 0
            and 100 * wap_minor < variant["wap_an"]
        )
        wgs_rare = (
            variant["wgs_an"] > 0
            and wgs_minor > 0
            and 100 * wgs_minor < variant["wgs_an"]
        )
        in_plof = variant["coding_mask"] == "plof_high" and wap_rare
        in_protein = wap_rare and wgs_rare
        if (mask == "plof" and not in_plof) or (
            mask == "protein" and not in_protein
        ):
            continue
        by_gene.setdefault(variant["gene"], []).append(variant)

    genes = sorted(
        (
            (min(variant["position"] for variant in variants_for_gene), gene)
            for gene, variants_for_gene in by_gene.items()
        ),
        key=lambda item: (item[0], item[1]),
    )
    burdens = []
    positions = []
    for position, gene in genes:
        positions.append(position)
        burden = np.zeros(len(sample_indices), dtype=np.float64)
        for variant in by_gene[gene]:
            raw = np.asarray(
                [
                    variant["dosages"][i]
                    if variant["dosages"][i] is not None
                    else -1.0
                    for i in sample_indices
                ],
                dtype=np.float64,
            )
            flip = (
                variant["a1"] == variant["alt"]
                and 2 * variant["wap_ac"] > variant["wap_an"]
            ) or (
                variant["a1"] == variant["ref"]
                and 2 * variant["wap_ac"] < variant["wap_an"]
            )
            if flip:
                raw = np.where(raw >= 0, 2.0 - raw, -1.0)
            observed = raw[raw >= 0]
            if np.unique(observed).size <= 1:
                continue
            mean = observed.mean()
            burden += np.where(raw >= 0, raw, mean)
        burdens.append(burden)
    return list(genes), np.asarray(positions), np.asarray(burdens)


def test_gene_burden_correlation_files(tmp_path):
    samples = [f"S{i}" for i in range(1, 7)]
    variants = [
        {
            "id": "A1",
            "position": 1_000_000,
            "gene": "A",
            "coding_mask": "plof_high",
            "wap_ac": 1,
            "wap_an": 1000,
            "wgs_ac": 1,
            "wgs_an": 1000,
            "dosages": [0, 1, 2, 0, 1, 2],
            "flag_plof": "True",
            "flag_protein": "True",
        },
        {
            "id": "A2",
            "position": 1_000_001,
            "gene": "A",
            "coding_mask": "plof_high",
            "wap_ac": 1,
            "wap_an": 1000,
            "wgs_ac": 1,
            "wgs_an": 1000,
            "dosages": [1, 0, 0, 1, 0, 0],
            "flag_plof": "True",
            "flag_protein": "True",
        },
        {
            "id": "B1",
            "position": 11_000_000,
            "gene": "B",
            "coding_mask": "protein_altering",
            "wap_ac": 1,
            "wap_an": 1000,
            "wgs_ac": 1,
            "wgs_an": 1000,
            "dosages": [0, 1, None, 0, 1, 2],
            "flag_plof": "False",
            "flag_protein": "True",
        },
        {
            "id": "D1",
            "position": 11_000_000,
            "gene": "D",
            "coding_mask": "plof_high",
            "wap_ac": 1,
            "wap_an": 1000,
            "wgs_ac": 1,
            "wgs_an": 1000,
            "dosages": [2, 1, 0, 2, 1, 0],
            "flag_plof": "True",
            "flag_protein": "True",
        },
        {
            "id": "C1",
            "position": 11_000_001,
            "gene": "C",
            "coding_mask": "plof_high",
            "wap_ac": 1,
            "wap_an": 1000,
            "wgs_ac": 1,
            "wgs_an": 1000,
            "dosages": [0, 0, 1, 1, 2, 2],
            "flag_plof": "True",
            "flag_protein": "True",
        },
        {
            "id": "F1",
            "position": 11_000_002,
            "gene": "F",
            "coding_mask": "plof_high",
            "wap_ac": 1,
            "wap_an": 1000,
            "wgs_ac": 1,
            "wgs_an": 1000,
            "dosages": [0, 0, 0, 1, 2, 0],
            "flag_plof": "True",
            "flag_protein": "True",
        },
        {
            "id": "E1",
            "position": 11_000_003,
            "gene": "E",
            "coding_mask": "plof_high",
            "wap_ac": 1,
            "wap_an": 1000,
            "wgs_ac": 1,
            "wgs_an": 1000,
            "dosages": [0, 0, 0, 0, 0, 0],
            "flag_plof": "True",
            "flag_protein": "True",
        },
        {
            "id": "G1",
            "position": 11_000_004,
            "gene": "G",
            "coding_mask": "plof_high",
            "wap_ac": 991,
            "wap_an": 1001,
            "wgs_ac": 991,
            "wgs_an": 1001,
            "dosages": [0, 0, 1, 2, 1, 0],
            "flag_plof": "True",
            "flag_protein": "True",
        },
    ]
    paths = _write_dataset(
        tmp_path,
        variants,
        samples,
        {
            "T_all": [1, 2, 3, 4, 5, 6],
            "T_three": [1, 2, 3, None, None, None],
        },
    )
    out_dir = tmp_path / "out"
    audit_dir = tmp_path / "audit"
    summary = BURDEN.run_panel(
        "A",
        bed_path=paths["bed"],
        bim_path=paths["bim"],
        fam_path=paths["fam"],
        sets_path=paths["sets"],
        wap_counts_path=paths["wap"],
        wgs_counts_path=paths["wgs"],
        phenotype_path=paths["pheno"],
        pca_path=paths["pca"],
        exclude_path=paths["exclude"],
        out_dir=out_dir,
        audit_dir=audit_dir,
        chromosomes=["chr1A"],
        expected_ns=["6", "3"],
    )
    assert summary["ns"] == ["6", "3"]

    expected_indices = {"6": np.arange(6), "3": np.arange(3)}
    for mask in ("plof", "protein"):
        for label in ("6", "3"):
            genes, positions, burdens = _reference_gene_burdens(
                variants, mask, expected_indices[label]
            )
            n_genes, anchors, offsets, values = _read_bc(
                out_dir / f"chr1A.{mask}.{label}.bc"
            )
            assert n_genes == len(genes)
            assert anchors.tolist() == positions.tolist()
            expected_offsets = [0]
            expected_values = []
            for i in range(len(genes)):
                row_values = []
                for j in range(i + 1, len(genes)):
                    if positions[j] - positions[i] <= 10_000_000:
                        if np.ptp(burdens[i]) == 0 or np.ptp(burdens[j]) == 0:
                            row_values.append(None)
                        else:
                            r = np.corrcoef(burdens[i], burdens[j])[0, 1]
                            row_values.append(
                                (np.clip(r, -1, 1) + 1) * 127
                            )
                expected_offsets.append(expected_offsets[-1] + len(row_values))
                expected_values.extend(row_values)
            assert offsets.tolist() == expected_offsets
            assert len(values) == len(expected_values)
            for actual, expected in zip(values.tolist(), expected_values):
                if expected is None:
                    assert actual == 255
                else:
                    low = int(np.rint(expected - 1e-9))
                    high = int(np.rint(expected + 1e-9))
                    assert actual in (low, high), (actual, expected, low, high)

            gene_rows = (out_dir / f"chr1A.{mask}.{label}.genes.tsv").read_text().splitlines()
            assert gene_rows[0] == "gene\tposition"
            assert gene_rows[1:] == [
                f"{gene}\t{position}" for gene, position in zip(
                    [item[1] for item in genes], positions
                )
            ]

    assert (out_dir / "chr1A.plof.6.genes.tsv").read_text().splitlines() == [
        "gene\tposition",
        "A\t1000000",
        "D\t11000000",
        "C\t11000001",
        "F\t11000002",
        "E\t11000003",
        "G\t11000004",
    ]
    assert (out_dir / "chr1A.protein.6.genes.tsv").read_text().splitlines() == [
        "gene\tposition",
        "A\t1000000",
        "B\t11000000",
        "D\t11000000",
        "C\t11000001",
        "F\t11000002",
        "E\t11000003",
        "G\t11000004",
    ]

    audit = pd.read_csv(audit_dir / "chr1A.plof.6.audit.tsv", sep="\t")
    indexed = audit.set_index("gene")
    assert indexed.loc["A", "n_variants_input"] == 2
    assert indexed.loc["A", "n_variants_tested"] == 2
    assert indexed.loc["A", "n_carriers"] == 6
    assert indexed.loc["F", "n_variants_tested"] == 1
    assert indexed.loc["F", "n_carriers"] == 2
    assert indexed.loc["E", "n_variants_input"] == 1
    assert indexed.loc["E", "n_variants_tested"] == 0
    assert indexed.loc["E", "n_carriers"] == 0
    audit_three = pd.read_csv(audit_dir / "chr1A.plof.3.audit.tsv", sep="\t")
    indexed_three = audit_three.set_index("gene")
    assert indexed_three.loc["A", "n_carriers"] == 3
    assert indexed_three.loc["F", "n_variants_tested"] == 0

    with pytest.raises(FileExistsError):
        BURDEN.run_panel(
            "A",
            bed_path=paths["bed"],
            bim_path=paths["bim"],
            fam_path=paths["fam"],
            sets_path=paths["sets"],
            wap_counts_path=paths["wap"],
            wgs_counts_path=paths["wgs"],
            phenotype_path=paths["pheno"],
            pca_path=paths["pca"],
            exclude_path=paths["exclude"],
            out_dir=out_dir,
            audit_dir=audit_dir,
            chromosomes=["chr1A"],
            expected_ns=["6", "3"],
        )
