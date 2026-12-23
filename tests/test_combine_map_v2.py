"""Unit tests for the v2 combine decision and the release tables built from it.

The rules under test are the ones a wrong answer would silently damage: which test
set a ploidy is read on, which pairs are excluded outright, and whether the
combine map, merge map and BAM map agree on the same taxon set.
"""

from __future__ import annotations

from pathlib import Path

import pandas as pd
import pytest

from genetics.genomics.sample.combine_map_v2 import (
    ALWAYS_MERGE_SOURCES,
    PLOIDY_GATE,
    assign_final_names,
    build_combine_map_v2,
    build_merged_taxa_bam_map,
    evaluate_pairs_v2,
    gate_summary,
    grouped_final_name,
    load_gate_evidence,
    read_taxa_map,
    subset_combine_map_for_subgenome,
    write_taxa_bam_map,
)


def _write_per_pair(path: Path, rows: list[dict]) -> Path:
    """Write a minimal identical-run table with the columns the loader requires."""
    frame = pd.DataFrame(rows)
    frame.to_csv(path, sep="\t", index=False)
    return path


def _evidence_row(
    pair: str,
    ploidy: str,
    *,
    pooled: float,
    longest: float,
    bad_pct: float,
    rule: str = "mismatch<=2",
) -> dict:
    return {
        "pair": pair,
        "ploidy": ploidy,
        "rule": rule,
        "genome_pooled": pooled,
        "longest_bad_mb": longest,
        "bad_frac_judged": bad_pct / 100.0,
        "window_set": "dup",
    }


def _write_taxa_map(path: Path, taxa: list[str]) -> Path:
    lines = [
        "Taxa\tCoverage-Of-All-Bams\tBams(A list of bams of the taxon, "
        "seperated by the delimiter of Tab)"
    ]
    lines += [f"{taxon}\t1.00\t/data/bam/{taxon}.bam" for taxon in taxa]
    path.write_text("\n".join(lines) + "\n")
    return path


# --------------------------------------------------------------------------- #
# evidence selection
# --------------------------------------------------------------------------- #
def test_evidence_is_read_from_the_test_set_the_ploidy_requires(tmp_path):
    """A diploid must come from `inter` and a hexaploid from `only`, not both."""
    only = _write_per_pair(
        tmp_path / "only.tsv",
        [
            _evidence_row("P1", "AABBDD", pooled=0.9990, longest=2.0, bad_pct=1.0),
            _evidence_row("P2", "DD", pooled=0.9970, longest=1.0, bad_pct=2.0),
        ],
    )
    inter = _write_per_pair(
        tmp_path / "inter.tsv",
        [
            _evidence_row("P1", "AABBDD", pooled=0.9975, longest=9.0, bad_pct=11.0),
            _evidence_row("P2", "DD", pooled=0.9999, longest=0.0, bad_pct=0.0),
        ],
    )
    evidence = load_gate_evidence(
        {"test_common_only": only, "test_common_inter": inter}
    ).set_index("pair")
    # P1 keeps the `only` numbers even though `inter` also scanned it.
    assert evidence.loc["P1", "test_set"] == "test_common_only"
    assert evidence.loc["P1", "genome_pooled"] == pytest.approx(0.9990)
    assert evidence.loc["P1", "longest_bad_mb"] == pytest.approx(2.0)
    # P2 keeps the `inter` numbers, which are the opposite extreme.
    assert evidence.loc["P2", "test_set"] == "test_common_inter"
    assert evidence.loc["P2", "genome_pooled"] == pytest.approx(0.9999)


def test_evidence_ignores_other_mismatch_rules(tmp_path):
    path = _write_per_pair(
        tmp_path / "only.tsv",
        [
            _evidence_row("P1", "AABBDD", pooled=0.999, longest=2.0, bad_pct=1.0),
            _evidence_row(
                "P1", "AABBDD", pooled=0.999, longest=90.0, bad_pct=40.0,
                rule="mismatch<=0",
            ),
        ],
    )
    evidence = load_gate_evidence({"test_common_only": path})
    assert len(evidence) == 1
    assert evidence.iloc[0]["longest_bad_mb"] == pytest.approx(2.0)


def test_evidence_reports_a_missing_column(tmp_path):
    path = tmp_path / "only.tsv"
    pd.DataFrame(
        [{"pair": "P1", "ploidy": "AABBDD", "rule": "mismatch<=2", "genome_pooled": 1.0}]
    ).to_csv(path, sep="\t", index=False)
    with pytest.raises(KeyError, match="longest_bad_mb"):
        load_gate_evidence({"test_common_only": path})


# --------------------------------------------------------------------------- #
# the gate
# --------------------------------------------------------------------------- #
def _decisions(rows: list[tuple[str, str, str, float, bool]]) -> pd.DataFrame:
    return pd.DataFrame(
        [
            {
                "germplasm_key": f"G{index}",
                "sample1": first,
                "sample2": second,
                "hom_ibs": ibs,
                "sources": sources,
                "merges": merged,
            }
            for index, (first, second, sources, ibs, merged) in enumerate(rows)
        ]
    )


def _evidence(rows: list[dict]) -> pd.DataFrame:
    frame = pd.DataFrame(rows)
    frame["bad_pct_judged"] = 100.0 * frame["bad_frac_judged"]
    # The loader guarantees one row per pair; the tests build evidence by hand, so
    # the test set each ploidy is read on is attached here.
    frame["test_set"] = [
        str(PLOIDY_GATE.get(ploidy, {}).get("test_set", ""))
        for ploidy in frame["ploidy"]
    ]
    return frame.loc[
        :,
        [
            "pair",
            "ploidy",
            "test_set",
            "genome_pooled",
            "longest_bad_mb",
            "bad_pct_judged",
        ],
    ]


def test_gate_merges_only_when_all_three_ceilings_hold():
    decisions = _decisions(
        [
            ("A", "B", "VMap3", 0.999, False),
            ("C", "D", "VMap3", 0.999, True),
        ]
    )
    evidence = _evidence(
        [
            _evidence_row("A__B", "AABBDD", pooled=0.999, longest=5.0, bad_pct=2.0),
            # The block ceiling fails: one 40 Mb stretch is a structural anomaly.
            _evidence_row("C__D", "AABBDD", pooled=0.999, longest=40.0, bad_pct=2.0),
        ]
    )
    result = evaluate_pairs_v2(decisions, evidence).set_index("pair")
    assert bool(result.loc["A__B", "v2_merges"]) is True
    assert result.loc["A__B", "v2_reason"] == "v2_gate"
    assert bool(result.loc["C__D", "v2_merges"]) is False
    assert result.loc["C__D", "v2_reason"] == "v2_gate failed on longest"


def test_gate_names_every_failing_ceiling():
    decisions = _decisions([("A", "B", "VMap3", 0.99, True)])
    evidence = _evidence(
        [_evidence_row("A__B", "AABBDD", pooled=0.99, longest=50.0, bad_pct=9.0)]
    )
    row = evaluate_pairs_v2(decisions, evidence).iloc[0]
    assert row["v2_reason"] == "v2_gate failed on bar+longest+pct"


def test_aa_never_merges_even_when_it_clears_the_numbers():
    """AA is excluded by policy, so a passing measurement still must not merge."""
    decisions = _decisions([("A", "B", "VMap3", 0.9995, True)])
    evidence = _evidence(
        [_evidence_row("A__B", "AA", pooled=0.9999, longest=0.0, bad_pct=0.0)]
    )
    row = evaluate_pairs_v2(decisions, evidence).iloc[0]
    assert bool(row["v2_merges"]) is False
    assert "ploidy excluded by policy" in row["v2_reason"]
    # The measurement is still reported, so the exclusion is visible as a choice.
    assert row["genome_pooled"] == pytest.approx(0.9999)


def test_cross_ploidy_pairs_have_no_rule_and_never_merge():
    decisions = _decisions([("A", "B", "VMap3", 0.99, False)])
    evidence = _evidence(
        [_evidence_row("A__B", "cross", pooled=0.68, longest=250.0, bad_pct=80.0)]
    )
    row = evaluate_pairs_v2(decisions, evidence).iloc[0]
    assert bool(row["v2_merges"]) is False
    assert row["v2_reason"] == "no ploidy rule (cross-ploidy pair)"


def test_watkins_merges_on_curation_without_evidence():
    decisions = _decisions([("A", "B", "Watkins", 0.94, True)])
    evidence = _evidence(
        [_evidence_row("Z__Y", "AABBDD", pooled=0.999, longest=0.0, bad_pct=0.0)]
    )
    row = evaluate_pairs_v2(decisions, evidence).iloc[0]
    assert bool(row["v2_merges"]) is True
    assert row["v2_reason"] == "watkins_all"
    assert bool(row["has_evidence"]) is False


def test_mixed_sources_are_not_watkins_only():
    decisions = _decisions([("A", "B", "VMap3+Watkins", 0.94, True)])
    evidence = _evidence(
        [_evidence_row("Z__Y", "AABBDD", pooled=0.999, longest=0.0, bad_pct=0.0)]
    )
    row = evaluate_pairs_v2(decisions, evidence).iloc[0]
    assert bool(row["watkins_only"]) is False
    # No scan for this pair, so v1 is carried over rather than invented.
    assert bool(row["v2_merges"]) is True
    assert "v1 decision carried over" in row["v2_reason"]


def test_unmeasured_pair_inherits_v1_and_says_so():
    decisions = _decisions([("A", "B", "VMap3", 0.998, False)])
    evidence = _evidence(
        [_evidence_row("Z__Y", "AABBDD", pooled=0.999, longest=0.0, bad_pct=0.0)]
    )
    row = evaluate_pairs_v2(decisions, evidence).iloc[0]
    assert bool(row["v2_merges"]) is False
    assert row["v2_reason"] == "no window scan; v1 decision carried over"


def test_missing_evidence_never_passes_a_ceiling():
    """A NaN measurement is not evidence of identity."""
    decisions = _decisions([("A", "B", "VMap3", 0.998, True)])
    evidence = _evidence(
        [{
            "pair": "A__B",
            "ploidy": "AABBDD",
            "test_set": "test_common_only",
            "genome_pooled": float("nan"),
            "longest_bad_mb": float("nan"),
            "bad_frac_judged": float("nan"),
            "bad_pct_judged": float("nan"),
        }]
    )
    row = evaluate_pairs_v2(decisions, evidence).iloc[0]
    assert bool(row["v2_merges"]) is False
    assert row["v2_reason"] == "v2_gate failed on bar+longest+pct"


def test_gate_summary_counts_each_population():
    decisions = _decisions(
        [
            ("A", "B", "VMap3", 0.999, True),
            ("C", "D", "VMap3", 0.999, True),
            ("E", "F", "Watkins", 0.9, True),
        ]
    )
    evidence = _evidence(
        [
            _evidence_row("A__B", "AABBDD", pooled=0.999, longest=2.0, bad_pct=1.0),
            _evidence_row("C__D", "AABBDD", pooled=0.990, longest=2.0, bad_pct=1.0),
        ]
    )
    summary = gate_summary(evaluate_pairs_v2(decisions, evidence))
    row = summary.loc[summary["ploidy"] == "AABBDD"].iloc[0]
    assert row["n_pairs"] == 2
    assert row["n_measured"] == 2
    assert row["n_merged"] == 1
    assert row["n_fail_bar"] == 1
    assert row["rule_bad_pct"] == pytest.approx(4.2)


# --------------------------------------------------------------------------- #
# combine map
# --------------------------------------------------------------------------- #
def _pairs_for_components() -> pd.DataFrame:
    """One germplasm, three samples, one blocked edge -> two components."""
    rows = [
        {
            "germplasm_key": "G1",
            "sample1": "A",
            "sample2": "B",
            "hom_ibs": 0.999,
            "sources": "VMap3",
            "merges": True,
            "ploidy": "AABBDD",
            "test_set": "test_common_only",
            "genome_pooled": 0.999,
            "longest_bad_mb": 2.0,
            "bad_pct_judged": 1.0,
            "v2_merges": True,
            "v2_reason": "v2_gate",
        },
        {
            "germplasm_key": "G1",
            "sample1": "B",
            "sample2": "C",
            "hom_ibs": 0.99,
            "sources": "VMap3",
            "merges": False,
            "ploidy": "AABBDD",
            "test_set": "test_common_only",
            "genome_pooled": 0.99,
            "longest_bad_mb": 80.0,
            "bad_pct_judged": 40.0,
            "v2_merges": False,
            "v2_reason": "v2_gate failed on bar+longest+pct",
        },
    ]
    return pd.DataFrame(rows)


def test_blocked_pair_splits_the_germplasm_into_two_rows(tmp_path):
    taxa = _write_taxa_map(tmp_path / "tbm.txt", ["A", "B", "C", "D"])
    combine_map = build_combine_map_v2(
        _pairs_for_components(),
        taxa_map=taxa,
        source_by_sample={"A": ["VMap3"], "B": ["VMap3"], "C": ["VMap3"]},
        name_by_sample={
            "A": {"germplasm_id": "G1", "germplasm_name": "g", "germplasm_name_cn": ""}
        },
    )
    # Two components from the one germplasm, plus D which formed no pair.
    assert len(combine_map) == 3
    merged = combine_map.loc[combine_map["n_members"] > 1]
    assert merged["members"].tolist() == ["A|B"]
    assert merged.iloc[0]["n_pairs_merged"] == 1
    assert merged.iloc[0]["n_pairs_blocked"] == 1
    assert "v2_gate failed" in merged.iloc[0]["blocked_pairs"]
    assert "D" in combine_map["members"].tolist()
    assert (
        combine_map.loc[combine_map["members"] == "D", "merge_basis"].iloc[0]
        == "singleton"
    )


def test_every_universe_taxon_appears_exactly_once(tmp_path):
    taxa = _write_taxa_map(tmp_path / "tbm.txt", ["A", "B", "C"])
    combine_map = build_combine_map_v2(
        _pairs_for_components().loc[lambda d: d["v2_merges"]],
        taxa_map=taxa,
        source_by_sample={"A": ["VMap3"], "B": ["VMap3"], "C": ["VMap3"]},
        name_by_sample={},
    )
    members = [
        member for row in combine_map["members"] for member in str(row).split("|")
    ]
    assert sorted(members) == ["A", "B", "C"]
    assert int(combine_map["n_members"].sum()) == 3


# --------------------------------------------------------------------------- #
# names
# --------------------------------------------------------------------------- #
def test_grouped_final_name_lists_each_class_once():
    assert grouped_final_name("ABD_0451|ABD_1063|P0361") == "ABD_0451_1063_P0361"
    assert grouped_final_name("CS_sg_2014_3X|CS_sg_2017_60X") == "CS_2014_2017"
    # A class with one member keeps that member's ID, trailing A included; two
    # members of the same class list their numbers once under the prefix. This is
    # the v1 behaviour, ported unchanged: the published map has P_1181_1183 for
    # P1181A|P1183A.
    assert grouped_final_name("P1499A") == "P1499A"
    assert grouped_final_name("P1181A|P1183A") == "P_1181_1183"


def test_final_names_take_the_curated_watkins_value():
    combine_map = pd.DataFrame(
        [
            {
                "germplasm_id": "W1",
                "sources": "Watkins:2",
                "members": "w1a|w1b",
                "n_members": 2,
            },
            {
                "germplasm_id": "G2",
                "sources": "VMap3:2",
                "members": "ABD_0451|ABD_1063",
                "n_members": 2,
            },
        ]
    )
    named = assign_final_names(combine_map, watkins_samc={"W1": "Triticum_w1"})
    assert named["final_name"].tolist() == ["Triticum_w1", "ABD_0451_1063"]


def test_duplicate_final_names_are_rejected():
    frame = pd.DataFrame(
        [
            {"germplasm_id": "G1", "sources": "VMap3:1", "members": "A", "n_members": 1},
            {"germplasm_id": "G2", "sources": "VMap3:1", "members": "A", "n_members": 1},
        ]
    )
    with pytest.raises(ValueError, match="duplicate final_name"):
        assign_final_names(frame, watkins_samc={})


def test_blank_final_name_is_rejected():
    frame = pd.DataFrame(
        [{"germplasm_id": "G1", "sources": "", "members": "", "n_members": 0}]
    )
    with pytest.raises(ValueError, match="no final_name"):
        assign_final_names(frame, watkins_samc={})


# --------------------------------------------------------------------------- #
# sub-genome subsetting and the BAM map
# --------------------------------------------------------------------------- #
def _named_combine_map() -> pd.DataFrame:
    return pd.DataFrame(
        [
            {
                "germplasm_id": "G1",
                "germplasm_name": "g1",
                "germplasm_name_cn": "",
                "final_name": "A_B",
                "members": "A|B",
                "n_members": 2,
                "sources": "VMap3:2",
                "n_pairs": 1,
                "n_pairs_merged": 1,
                "n_pairs_blocked": 0,
                "blocked_pairs": "",
                "n_low_coverage_members": 0,
                "low_coverage_members": "",
                "merge_basis": "v2_gate",
                "ploidy": "AABBDD",
                "test_set": "test_common_only",
                "min_genome_pooled": 0.999,
                "max_longest_bad_mb": 1.0,
                "max_bad_pct": 0.5,
            },
            {
                "germplasm_id": "G2",
                "germplasm_name": "g2",
                "germplasm_name_cn": "",
                "final_name": "C_D",
                "members": "C|D",
                "n_members": 2,
                "sources": "VMap3:2",
                "n_pairs": 1,
                "n_pairs_merged": 1,
                "n_pairs_blocked": 0,
                "blocked_pairs": "",
                "n_low_coverage_members": 0,
                "low_coverage_members": "",
                "merge_basis": "v2_gate",
                "ploidy": "AABBDD",
                "test_set": "test_common_only",
                "min_genome_pooled": 0.999,
                "max_longest_bad_mb": 1.0,
                "max_bad_pct": 0.5,
            },
        ]
    )


def test_subgenome_subset_drops_spanning_rows_and_reemits_singletons():
    """A merge spanning sub-genomes is not a valid taxon for either of them."""
    subset = subset_combine_map_for_subgenome(_named_combine_map(), ["A", "B", "C"])
    names = subset["final_name"].tolist()
    # A|B survives (both in this sub-genome), C|D cannot (D is absent), so C comes
    # back as a singleton and D simply does not exist here.
    assert "A_B" in names
    assert "C_D" not in names
    assert "C" in names
    assert "D" not in names
    covered = [
        member for row in subset["members"] for member in str(row).split("|")
    ]
    assert sorted(covered) == ["A", "B", "C"]


def test_subgenome_subset_rejects_a_merged_name_that_is_a_source():
    """``A . A B`` is self-referential, so a merged name cannot be a source taxon."""
    frame = _named_combine_map()
    frame.loc[0, "final_name"] = "A"  # the merge A|B named after its own member
    with pytest.raises(ValueError, match="also source taxa"):
        subset_combine_map_for_subgenome(frame, ["A", "B"])


def test_subgenome_subset_allows_a_singleton_named_after_itself():
    """A singleton's name is its taxon, which must not trip the collision check."""
    frame = _named_combine_map().loc[lambda d: d["final_name"] == "A_B"]
    subset = subset_combine_map_for_subgenome(frame, ["A", "B", "C"])
    assert sorted(subset["final_name"]) == ["A_B", "C"]


def test_merged_bam_map_sums_coverage_and_collapses_duplicate_bams(tmp_path):
    path = tmp_path / "tbm.txt"
    path.write_text(
        "Taxa\tCoverage-Of-All-Bams\tBams\n"
        "A\t2.50\t/data/a.bam\n"
        "B\t3.25\t/data/b.bam\n"
        "C\t1.00\t/data/a.bam\n"
    )
    merged, audit = build_merged_taxa_bam_map(path, _named_combine_map())
    by_taxon = merged.set_index("taxon")
    assert by_taxon.loc["A_B", "coverage"] == pytest.approx(5.75)
    # C's BAM is the same file as A's, so it must not be listed twice.
    assert by_taxon.loc["C_D", "coverage"] == pytest.approx(1.00)
    assert by_taxon.loc["C_D", "bams"] == ["/data/a.bam"]
    # D is absent from this map: reported, not silently dropped from the audit.
    row = audit.loc[audit["final_name"] == "C_D"].iloc[0]
    assert row["n_missing"] == 1
    assert row["missing_members"] == "D"


def test_merged_bam_map_can_require_every_member(tmp_path):
    path = tmp_path / "tbm.txt"
    path.write_text(
        "Taxa\tCoverage-Of-All-Bams\tBams\nA\t1.0\t/data/a.bam\nB\t1.0\t/data/b.bam\n"
    )
    with pytest.raises(ValueError, match="absent from the map"):
        build_merged_taxa_bam_map(path, _named_combine_map(), require_all_members=True)


def test_written_bam_map_round_trips(tmp_path):
    path = tmp_path / "tbm.txt"
    path.write_text(
        "Taxa\tCoverage-Of-All-Bams\tBams\n"
        "A\t2.50\t/data/a.bam\n"
        "B\t3.25\t/data/b.bam\n"
    )
    merged, _ = build_merged_taxa_bam_map(path, _named_combine_map())
    out = write_taxa_bam_map(merged, tmp_path / "out.txt")
    lines = out.read_text().splitlines()
    assert lines[0].startswith("Taxa\tCoverage-Of-All-Bams\tBams")
    assert lines[1].split("\t") == ["A_B", "5.75", "/data/a.bam", "/data/b.bam"]


def test_read_taxa_map_skips_the_header(tmp_path):
    path = _write_taxa_map(tmp_path / "tbm.txt", ["A", "B"])
    assert read_taxa_map(path) == ["A", "B"]


def test_watkins_constant_is_the_only_unconditional_source():
    assert ALWAYS_MERGE_SOURCES == frozenset({"Watkins"})


def test_ploidy_gate_reads_diploids_on_inter_and_polyploids_on_only():
    assert PLOIDY_GATE["DD"]["test_set"] == "test_common_inter"
    assert PLOIDY_GATE["AA"]["test_set"] == "test_common_inter"
    assert PLOIDY_GATE["AABB"]["test_set"] == "test_common_only"
    assert PLOIDY_GATE["AABBDD"]["test_set"] == "test_common_only"
    assert PLOIDY_GATE["AA"]["allow_merge"] is False
