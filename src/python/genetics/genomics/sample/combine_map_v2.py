"""Version 2 of the germplasm combine decision, and the release tables built from it.

The v1 map merged a pair when its hom-SNP IBS exceeded a single global 0.999
cutoff, which is a whole-genome average over every window the two samples share.
That number is blind to *where* the differences sit: a pair identical over 99.9 %
of the genome but carrying one 100 Mb block of total disagreement scores the same
as a pair whose mismatches are scattered one site at a time across every
chromosome. It is also blind to how much of the genome could be measured at all,
because a window with too few informative sites contributes nothing to the
numerator and nothing to the denominator.

v2 therefore gates on three quantities together, each read on the test set that
can actually resolve it:

``hom-SNP IBS``
    whole-genome identity, site-weighted over all shared subgenomes
    (``genome_pooled``). The *what* - are these the same genotype.
``longest bad block``
    the single longest stretch of consecutive 1 Mb windows that fail the
    mismatch rule (``longest_bad_mb``). The *shape* - one 100 Mb block is a
    mis-assigned subgenome or an assembly collapse, not a diverged accession.
``total bad share``
    bad length over the *judged* length, i.e. over the windows whose own site
    count cleared the threshold (``bad_frac_judged``). The *how much*, on a
    denominator that a low-coverage sample cannot inflate.

The thresholds are per ploidy because the four classes are not comparable: a
diploid has one subgenome and therefore one IBS estimate with no averaging, a
hexaploid's ``pooled`` value mixes three genomes of very different diversity, and
the two have different numbers of resolvable windows.

``AA`` is excluded outright rather than thresholded. Its maximum over all 4 560
AA pairs on ``test_common_inter`` is 0.9952, so no bar that could be justified
would admit a pair, and the reference genome for the A subgenome is the least
reliable of the three - the decision is a policy about evidence quality, not a
cutoff that happens to fall above the data.
"""

from __future__ import annotations

import logging
import re
from collections.abc import Mapping, Sequence
from pathlib import Path

import numpy as np
import pandas as pd

logger = logging.getLogger(__name__)

# One rule per ploidy. ``test_set`` names the published module whose identical-run
# table supplies the evidence; ``allow_merge`` False means "evaluate and report,
# but never merge", which is how AA stays excluded without hiding its numbers.
# The three ceilings per ploidy. `bar` is a floor (whole-genome hom-SNP IBS) and
# the other two are caps (bad share of the scored windows, and the longest single
# bad block), all compared on the test set named beside them.
#
# The polyploid share cap is 4.2 %, not 3 %. The share can only ever decide among
# the pairs that already clear both the bar and the block, and on `only` there are
# 340 such pairs with only 14 above 3 %; the clean set's shares run to 3.7115 %
# and then jump to 4.0542 %, so 4.2 % lands in an empty stretch. Any value in
# (3.71, 4.05] gives the same release, and the >=2x Watkins q90 (4.484 %) sits
# just above it - a data-driven and a gap-driven choice agreeing. At 3 % the cap
# instead cut into a pile-up of four pairs between 2.97 % and 3.05 %.
PLOIDY_GATE: dict[str, dict[str, object]] = {
    "AABBDD": {
        "test_set": "test_common_only",
        "bar": 0.996,
        "longest_mb": 8.0,
        "bad_pct": 4.2,
        "allow_merge": True,
    },
    "AABB": {
        "test_set": "test_common_only",
        "bar": 0.996,
        "longest_mb": 8.0,
        "bad_pct": 4.2,
        "allow_merge": True,
    },
    "DD": {
        "test_set": "test_common_inter",
        "bar": 0.996,
        "longest_mb": 8.0,
        "bad_pct": 0.5,
        "allow_merge": True,
    },
    "AA": {
        "test_set": "test_common_inter",
        "bar": 0.996,
        "longest_mb": 8.0,
        "bad_pct": 0.5,
        "allow_merge": False,
    },
}

# Pairs whose endpoints are all Watkins merge on curation, not on measurement:
# they were combined in the source collections before any sequencing, and the
# 4 772 such pairs have no per-window scan at all. Kept as a named constant so the
# exception is visible in one place instead of buried in a branch.
ALWAYS_MERGE_SOURCES: frozenset[str] = frozenset({"Watkins"})

# A ploidy with no rule (``cross``, i.e. two samples of different ploidy) never
# merges. Cross-ploidy pairs cannot be the same germplasm and their IBS is
# meaningless, so they are reported with a reason instead of a verdict.
UNKNOWN_PLOIDY_REASON = "no ploidy rule (cross-ploidy pair)"

DECISION_COLUMNS = (
    "germplasm_key",
    "sample1",
    "sample2",
    "hom_ibs",
    "sources",
    "merges",
)


def pair_key(first: str, second: str) -> str:
    """The key the identical-run tables use: ``sample1__sample2``."""
    return f"{first}__{second}"


def select_rule(ploidy: str, rules: Mapping[str, Mapping[str, object]]) -> Mapping[str, object] | None:
    """The rule for one ploidy, or ``None`` when the class has none."""
    return rules.get(ploidy)


def load_gate_evidence(
    per_pair_paths: Mapping[str, str | Path],
    *,
    rules: Mapping[str, Mapping[str, object]] = PLOIDY_GATE,
    rule: str = "mismatch<=2",
) -> pd.DataFrame:
    """One evidence row per pair, taken from the test set its ploidy requires.

    Every test set scans the same candidate pairs, so the same ``pair`` key exists
    in all of them with different numbers. Which one applies is decided by the
    ploidy rule (``test_set`` in ``PLOIDY_GATE``), not by availability: a diploid
    is read on ``test_common_inter`` and a hexaploid on ``test_common_only`` even
    though both scans cover both. Reading the "wrong" set is not a fallback - it
    is the difference between 3 merges and 353 for the same pairs.

    Only the ``rule`` rows are read (default ``mismatch<=2``); the other mismatch
    ceilings describe the same pairs under a different window tolerance, and
    mixing them would silently multiply every pair.

    Returns ``pair``, ``ploidy``, ``test_set`` (the one actually used), and the
    three gate quantities in gate units - ``genome_pooled``, ``longest_bad_mb``,
    and ``bad_pct_judged`` (percent, because the thresholds are quoted in percent).
    """
    frames: list[pd.DataFrame] = []
    for test_set, path in per_pair_paths.items():
        table = pd.read_csv(path, sep="\t")
        part = table.loc[table["rule"] == rule].copy()
        if part.empty:
            continue
        missing = {
            "genome_pooled",
            "longest_bad_mb",
            "bad_frac_judged",
        } - set(part.columns)
        if missing:
            raise KeyError(
                f"{test_set}: the identical-run table has no {sorted(missing)}; "
                "re-run that stage so the v2 evidence is published"
            )
        part["test_set"] = str(test_set)
        part["bad_pct_judged"] = 100.0 * part["bad_frac_judged"]
        frames.append(
            part.loc[
                :,
                [
                    "pair",
                    "ploidy",
                    "test_set",
                    "genome_pooled",
                    "longest_bad_mb",
                    "bad_pct_judged",
                    "window_set",
                ],
            ]
        )
    if not frames:
        raise ValueError("no evidence rows; every per-pair table was empty")
    stacked = pd.concat(frames, ignore_index=True)

    # Keep, per row, only the scan its own ploidy is read on.
    required = {
        ploidy: str(spec["test_set"]) for ploidy, spec in rules.items()
    }
    keep = [
        required.get(str(ploidy)) == str(test_set)
        for ploidy, test_set in zip(stacked["ploidy"], stacked["test_set"])
    ]
    evidence = stacked.loc[pd.Series(keep, index=stacked.index)].reset_index(drop=True)
    duplicated = evidence["pair"][evidence["pair"].duplicated()].unique()
    if duplicated.size:
        # After the per-ploidy filter a pair can only repeat if it is reported
        # under two ploidies, which means the rule cannot choose - a data problem
        # to fix, not a tie to break here.
        raise ValueError(
            f"{duplicated.size} pairs carry more than one ploidy across the "
            f"required test sets (e.g. {duplicated[:3].tolist()})"
        )
    return evidence


def evaluate_pairs_v2(
    decisions: pd.DataFrame,
    evidence: pd.DataFrame,
    *,
    rules: Mapping[str, Mapping[str, object]] = PLOIDY_GATE,
    always_merge_sources: frozenset[str] = ALWAYS_MERGE_SOURCES,
) -> pd.DataFrame:
    """Apply the v2 gate to every candidate pair.

    The output keeps one row per input pair and adds, for each pair, the rule that
    was applied, the evidence it was applied to, the three individual verdicts and
    the final one. Keeping the parts separate is what makes a rejection auditable:
    "failed on the block, not on the bar" is a different statement from "failed".

    Pairs are classified in a fixed order, and the first match wins:

    1. **Watkins-only** - merge on curation. These have no window scan.
    2. **No evidence** - the pair is not in any identical-run table, so its ploidy
       is unknown as well as its measurements. Its v1 decision is carried over and
       labelled, because inventing a verdict for an unmeasured pair is worse than
       inheriting one - and there is no ploidy to apply a ploidy rule to.
    3. **Ploidy has no rule** (``cross``) - report, never merge.
    4. **Ploidy rule says no** (``AA``) - report the numbers, never merge.
    5. **Measured** - the three-way gate.

    The order matters in one place: "no evidence" has to be tested before "no
    rule", because an unmeasured pair has no ploidy at all and would otherwise be
    mistaken for a cross-ploidy pair and silently lose its inherited decision.
    """
    frame = decisions.copy().reset_index(drop=True)
    for column in DECISION_COLUMNS:
        if column not in frame:
            raise KeyError(f"decisions table has no {column!r} column")
    frame["pair"] = [
        pair_key(str(first), str(second))
        for first, second in zip(frame["sample1"], frame["sample2"])
    ]

    lookup = evidence.set_index("pair")
    frame["ploidy"] = frame["pair"].map(lookup["ploidy"])
    frame["test_set"] = frame["pair"].map(lookup["test_set"])
    frame["genome_pooled"] = frame["pair"].map(lookup["genome_pooled"])
    frame["longest_bad_mb"] = frame["pair"].map(lookup["longest_bad_mb"])
    frame["bad_pct_judged"] = frame["pair"].map(lookup["bad_pct_judged"])

    frame["rule_bar"] = np.nan
    frame["rule_longest_mb"] = np.nan
    frame["rule_bad_pct"] = np.nan
    for ploidy, rule in rules.items():
        mask = frame["ploidy"] == ploidy
        if not mask.any():
            continue
        frame.loc[mask, "rule_bar"] = float(rule["bar"])
        frame.loc[mask, "rule_longest_mb"] = float(rule["longest_mb"])
        frame.loc[mask, "rule_bad_pct"] = float(rule["bad_pct"])

    # The three verdicts, NaN evidence never passing. A missing value means "not
    # measured", and an unmeasured quantity cannot be shown to clear a ceiling.
    frame["pass_bar"] = (frame["genome_pooled"] >= frame["rule_bar"]).astype(bool)
    frame["pass_longest"] = (
        frame["longest_bad_mb"] <= frame["rule_longest_mb"]
    ).astype(bool)
    frame["pass_pct"] = (frame["bad_pct_judged"] <= frame["rule_bad_pct"]).astype(
        bool
    )
    frame["gate_pass"] = (
        frame["pass_bar"] & frame["pass_longest"] & frame["pass_pct"]
    )

    frame["watkins_only"] = [
        bool(str(sources).strip())
        and set(str(sources).split("+")) <= set(always_merge_sources)
        for sources in frame["sources"]
    ]
    frame["has_evidence"] = frame["pair"].isin(set(evidence["pair"]))
    frame["allow_merge"] = (
        frame["ploidy"]
        .map({ploidy: bool(rule["allow_merge"]) for ploidy, rule in rules.items()})
        .fillna(False)
        .astype(bool)
    )
    frame["has_rule"] = frame["ploidy"].isin(list(rules))

    # The classification is written as one ordered series of masks rather than a
    # chain of assignments, so the precedence is explicit and a later branch
    # cannot silently overwrite an earlier verdict.
    merge = pd.Series(False, index=frame.index)
    reason = pd.Series("", index=frame.index, dtype=object)

    watkins = frame["watkins_only"]
    merge[watkins] = True
    reason[watkins] = "watkins_all"

    unmeasured = ~watkins & ~frame["has_evidence"]
    # Inheriting v1 is the only honest option for an unmeasured pair; the reason
    # string says so, so the row is never mistaken for a measurement.
    merge[unmeasured] = frame.loc[unmeasured, "merges"].astype(bool)
    reason[unmeasured] = "no window scan; v1 decision carried over"

    cross = ~watkins & frame["has_evidence"] & ~frame["has_rule"]
    merge[cross] = False
    reason[cross] = UNKNOWN_PLOIDY_REASON

    excluded = (
        ~watkins & frame["has_evidence"] & frame["has_rule"] & ~frame["allow_merge"]
    )
    merge[excluded] = False
    reason[excluded] = "ploidy excluded by policy (AA: reference-genome error too large)"

    measured = ~watkins & frame["has_evidence"] & frame["allow_merge"]
    merge[measured] = frame.loc[measured, "gate_pass"].astype(bool)
    # Say which ceiling failed, not just that one did: "failed on the block" and
    # "failed on the bar" mean different things about the pair.
    sides = ("bar", "longest", "pct")
    failed_text = [
        "+".join(side for side, ok in zip(sides, verdicts) if not ok)
        for verdicts in zip(
            frame["pass_bar"].astype(bool),
            frame["pass_longest"].astype(bool),
            frame["pass_pct"].astype(bool),
        )
    ]
    frame["failed_on"] = failed_text
    reason[measured] = [
        "v2_gate" if ok else f"v2_gate failed on {failed}"
        for ok, failed in zip(
            frame.loc[measured, "gate_pass"].astype(bool),
            frame.loc[measured, "failed_on"],
        )
    ]

    frame["v2_merges"] = merge.astype(bool)
    frame["v2_reason"] = reason
    return frame


def gate_summary(pairs: pd.DataFrame) -> pd.DataFrame:
    """Counts per ploidy and test set: measured, passed, blocked, and why.

    Published so a reader can check the rule without re-deriving it, and so a
    future threshold change shows its effect as a diff of this table.
    """
    rows = []
    grouped = pairs.groupby(["ploidy", "test_set"], dropna=False, sort=True)
    for (ploidy, test_set), group in grouped:
        measured = group.loc[group["has_evidence"].astype(bool)]
        rows.append(
            {
                "ploidy": ploidy,
                "test_set": test_set,
                "n_pairs": int(len(group)),
                "n_measured": int(len(measured)),
                "n_merged": int(group["v2_merges"].sum()),
                "n_v1_merged": int(group["merges"].astype(bool).sum()),
                "n_fail_bar": int((~measured["pass_bar"]).sum()) if len(measured) else 0,
                "n_fail_longest": (
                    int((~measured["pass_longest"]).sum()) if len(measured) else 0
                ),
                "n_fail_pct": (
                    int((~measured["pass_pct"]).sum()) if len(measured) else 0
                ),
                "rule_bar": group["rule_bar"].iloc[0],
                "rule_longest_mb": group["rule_longest_mb"].iloc[0],
                "rule_bad_pct": group["rule_bad_pct"].iloc[0],
            }
        )
    return pd.DataFrame(rows)


class UnionFind:
    """Disjoint-set used to turn merged pairs into connected components."""

    def __init__(self) -> None:
        self.parent: dict[str, str] = {}

    def find(self, item: str) -> str:
        self.parent.setdefault(item, item)
        while self.parent[item] != item:
            self.parent[item] = self.parent[self.parent[item]]
            item = self.parent[item]
        return item

    def union(self, first: str, second: str) -> None:
        root_a, root_b = self.find(first), self.find(second)
        if root_a != root_b:
            self.parent[root_b] = root_a

    def groups(self, items: Sequence[str]) -> list[list[str]]:
        buckets: dict[str, list[str]] = {}
        for item in items:
            buckets.setdefault(self.find(item), []).append(item)
        return [sorted(members) for members in buckets.values()]


def build_combine_map_v2(
    pairs: pd.DataFrame,
    *,
    taxa_map: str | Path,
    source_by_sample: Mapping[str, Sequence[str]],
    name_by_sample: Mapping[str, Mapping[str, str]],
    coverage_by_sample: Mapping[str, float] | None = None,
    low_coverage_below: float = 2.0,
) -> pd.DataFrame:
    """One row per merged component, in the release layout.

    Same columns as v1 plus the evidence that decided each component, so a row
    can be read without going back to the pair table. Components are computed per
    curated germplasm, which is what lets a blocked pair split a germplasm into
    several rows instead of vetoing the whole group.

    ``taxa_map`` is the taxaBamMap whose taxon column defines the universe: every
    taxon in it gets a row, either as a component member or as a singleton. Using
    the map (rather than the pair table) is what guarantees the combine map and
    the release VCF cover the same samples.
    """
    universe = read_taxa_map(taxa_map)
    coverage = coverage_by_sample or {}

    rows: list[dict[str, object]] = []
    seen: set[str] = set()
    for key, group in pairs.groupby("germplasm_key", sort=False):
        members = sorted(set(group["sample1"]) | set(group["sample2"]))
        uf = UnionFind()
        for member in members:
            uf.find(member)
        for edge in group.loc[group["v2_merges"].astype(bool)].itertuples():
            uf.union(str(edge.sample1), str(edge.sample2))
        blocked = group.loc[~group["v2_merges"].astype(bool)]
        for component in uf.groups(members):
            seen.update(component)
            sources: dict[str, int] = {}
            low: list[str] = []
            for member in component:
                for source in source_by_sample.get(member, ()):
                    sources[source] = sources.get(source, 0) + 1
                value = coverage.get(member)
                if value is not None and value < low_coverage_below:
                    low.append(f"{member}({value:.2f}x)")
            touching = blocked.loc[
                blocked["sample1"].isin(component) | blocked["sample2"].isin(component)
            ]
            inside = group.loc[
                group["v2_merges"].astype(bool)
                & group["sample1"].isin(component)
                & group["sample2"].isin(component)
            ]
            first = name_by_sample.get(component[0], {})
            reasons = sorted(set(inside["v2_reason"])) if len(inside) else []
            rows.append(
                {
                    "germplasm_id": first.get("germplasm_id", ""),
                    "germplasm_name": first.get("germplasm_name", ""),
                    "germplasm_name_cn": first.get("germplasm_name_cn", ""),
                    "members": "|".join(component),
                    "n_members": len(component),
                    "sources": "|".join(
                        f"{source}:{count}"
                        for source, count in sorted(sources.items())
                    ),
                    "n_pairs": len(component) * (len(component) - 1) // 2,
                    "n_pairs_merged": int(len(inside)),
                    "n_pairs_blocked": int(len(touching)),
                    "blocked_pairs": "|".join(
                        f"{row.sample1}-{row.sample2}"
                        f"(ibs {row.genome_pooled:.4f}, block "
                        f"{row.longest_bad_mb:g} Mb, bad {row.bad_pct_judged:.2f} %, "
                        f"{row.v2_reason})"
                        for row in touching.itertuples()
                    ),
                    "n_low_coverage_members": len(low),
                    "low_coverage_members": "|".join(low),
                    "merge_basis": (
                        "singleton" if len(component) == 1 else "+".join(reasons)
                    ),
                    "ploidy": (
                        inside["ploidy"].iloc[0]
                        if len(inside)
                        else (touching["ploidy"].iloc[0] if len(touching) else "")
                    ),
                    "test_set": (
                        inside["test_set"].iloc[0]
                        if len(inside)
                        else (touching["test_set"].iloc[0] if len(touching) else "")
                    ),
                    "min_genome_pooled": float(inside["genome_pooled"].min())
                    if len(inside)
                    else np.nan,
                    "max_longest_bad_mb": float(inside["longest_bad_mb"].max())
                    if len(inside)
                    else np.nan,
                    "max_bad_pct": float(inside["bad_pct_judged"].max())
                    if len(inside)
                    else np.nan,
                }
            )

    # Every taxon has to appear, or the release VCF loses a sample: a taxon that
    # formed no pair, or one that is not in any curation row, still needs a row.
    for taxon in universe:
        if taxon in seen:
            continue
        meta = name_by_sample.get(taxon, {})
        value = coverage.get(taxon)
        rows.append(
            {
                "germplasm_id": meta.get("germplasm_id", ""),
                "germplasm_name": meta.get("germplasm_name", ""),
                "germplasm_name_cn": meta.get("germplasm_name_cn", ""),
                "members": taxon,
                "n_members": 1,
                "sources": "|".join(
                    f"{source}:1" for source in sorted(source_by_sample.get(taxon, ()))
                ),
                "n_pairs": 0,
                "n_pairs_merged": 0,
                "n_pairs_blocked": 0,
                "blocked_pairs": "",
                "n_low_coverage_members": int(
                    value is not None and value < low_coverage_below
                ),
                "low_coverage_members": (
                    f"{taxon}({value:.2f}x)"
                    if value is not None and value < low_coverage_below
                    else ""
                ),
                "merge_basis": "singleton",
                "ploidy": "",
                "test_set": "",
                "min_genome_pooled": np.nan,
                "max_longest_bad_mb": np.nan,
                "max_bad_pct": np.nan,
            }
        )

    result = pd.DataFrame(rows)
    return result.sort_values(
        ["germplasm_name", "n_members"], ascending=[True, False], kind="mergesort"
    ).reset_index(drop=True)


def read_taxa_map(path: str | Path) -> list[str]:
    """Taxon column of a taxaBamMap, header skipped, file order kept."""
    taxa: list[str] = []
    with Path(path).open() as handle:
        next(handle, None)
        for line in handle:
            name = line.split("\t", 1)[0].strip()
            if name:
                taxa.append(name)
    return taxa


def read_taxa_bam_rows(path: str | Path) -> dict[str, tuple[str, list[str]]]:
    """Taxon -> (coverage string, BAM paths) from a taxaBamMap."""
    rows: dict[str, tuple[str, list[str]]] = {}
    with Path(path).open() as handle:
        next(handle, None)
        for line in handle:
            fields = line.rstrip("\n").split("\t")
            if not fields or not fields[0].strip():
                continue
            taxa = fields[0].strip()
            cov = fields[1].strip() if len(fields) > 1 else ""
            bams = [field for field in fields[2:] if field.strip()]
            rows[taxa] = (cov, bams)
    return rows


def subset_combine_map_for_subgenome(
    combine_map: pd.DataFrame,
    taxa: Sequence[str],
) -> pd.DataFrame:
    """The rows of a combine map whose members all belong to one sub-genome.

    A merged germplasm whose members span sub-genomes is not a valid taxon for any
    single one of them: TIGER validates every source of a ``-p`` line against the
    ``-b`` map of the chromosome being scanned, so a D-only source in the A table
    fails. v1 dropped such rows and re-emitted their in-sub-genome members as
    singletons, and v2 keeps that rule for the same reason.

    Every taxon of ``taxa`` ends up covered exactly once: the merged rows that
    survive, plus a singleton row for any taxon they do not cover. A surviving
    merged name that collides with a taxon ID would be ambiguous in the output, so
    that is an error rather than a silent rename.
    """
    present = set(taxa)
    kept: list[dict[str, object]] = []
    dropped = 0
    for row in combine_map.itertuples(index=False):
        record = row._asdict()
        members = [name for name in str(record["members"]).split("|") if name]
        if all(member in present for member in members):
            kept.append(record)
        else:
            dropped += 1
    covered = {
        member for record in kept for member in str(record["members"]).split("|")
    }
    orphans = [taxon for taxon in taxa if taxon not in covered]
    rows = kept + [
        {
            "germplasm_id": "",
            "germplasm_name": "",
            "germplasm_name_cn": "",
            "final_name": taxon,
            "members": taxon,
            "n_members": 1,
            "sources": "",
            "n_pairs": 0,
            "n_pairs_merged": 0,
            "n_pairs_blocked": 0,
            "blocked_pairs": "",
            "n_low_coverage_members": 0,
            "low_coverage_members": "",
            "merge_basis": "singleton",
            "ploidy": "",
            "test_set": "",
            "min_genome_pooled": np.nan,
            "max_longest_bad_mb": np.nan,
            "max_bad_pct": np.nan,
            "final_name_orphan": True,
        }
        for taxon in orphans
    ]
    frame = pd.DataFrame(rows)
    names = frame["final_name"].astype(str)
    if names.duplicated().any():
        repeated = names[names.duplicated()].unique()
        raise ValueError(
            f"{repeated.size} taxon names collide after sub-genome subsetting "
            f"(e.g. {repeated[:3].tolist()})"
        )
    # A *merged* name that is also a source taxon would make the -p line
    # self-referential (``A . A B``), which TIGER cannot resolve, and two taxa
    # would occupy one name in the release. A singleton is exempt by definition:
    # its name is its own taxon.
    merged_names = {
        str(row.final_name)
        for row in frame.itertuples()
        if len([name for name in str(row.members).split("|") if name]) > 1
    }
    sources = {
        member for row in frame.itertuples() for member in str(row.members).split("|")
    }
    ambiguous = sorted(merged_names & sources)
    if ambiguous:
        raise ValueError(
            f"{len(ambiguous)} merged names are also source taxa "
            f"({ambiguous[:3]}); the release would have two taxa under one name"
        )
    logger.info(
        "sub-genome subset: kept %s rows, dropped %s spanning rows, %s orphan "
        "singletons",
        len(kept),
        dropped,
        len(orphans),
    )
    return frame.reset_index(drop=True)


def build_merged_taxa_bam_map(
    taxa_bam_path: str | Path,
    combine_map: pd.DataFrame,
    *,
    require_all_members: bool = False,
) -> tuple[pd.DataFrame, pd.DataFrame]:
    """A taxaBamMap keyed by the merged taxon, with member BAMs concatenated.

    The published ``final.<sub>.taxaBamMap.txt`` is keyed by *source* taxon, and
    TIGER's ``-p`` merge map turns those into merged columns at scan time. This
    function produces the other view - the map you need once the merge decision is
    settled, e.g. to read per-merged-taxon coverage or to release a VCF whose
    columns are already final names. Rows are one per ``final_name``.

    Coverage is **summed** over members, which matches what TIGER does when
    ``-p`` carries ``coverage = .``: the merged taxon's depth is the sum of its
    sources'. BAM paths are concatenated in ``members`` order with duplicates
    collapsed, because a member listed twice would double-count its reads.

    A taxon absent from this sub-genome's map has no BAMs to contribute: its
    germplasm is simply not part of that sub-genome, which is normal (a D-only
    sample is absent from the A map). ``require_all_members`` turns that into an
    error instead, for the case where a partial merged taxon would be wrong.

    Returns the map and a per-row audit (members, found, missing, BAM count,
    summed coverage), so the difference between "not in this sub-genome" and "a
    curation name that does not resolve" stays visible.
    """
    rows_by_taxon = read_taxa_bam_rows(taxa_bam_path)
    output: list[dict[str, object]] = []
    audit: list[dict[str, object]] = []
    for row in combine_map.itertuples():
        members = [name for name in str(row.members).split("|") if name]
        found = [name for name in members if name in rows_by_taxon]
        missing = [name for name in members if name not in rows_by_taxon]
        if missing and require_all_members:
            raise ValueError(
                f"{row.final_name}: {len(missing)} member(s) absent from the map "
                f"({', '.join(missing[:5])}); pass require_all_members=False for a "
                "sub-genome that legitimately lacks them"
            )
        coverage = 0.0
        bams: list[str] = []
        for name in found:
            cov_text, member_bams = rows_by_taxon[name]
            try:
                coverage += float(cov_text)
            except (TypeError, ValueError):
                # A non-numeric coverage (e.g. '.') cannot be summed. Keep the
                # total as the sum of the numeric members and let the audit show
                # which member contributed nothing.
                pass
            for bam in member_bams:
                if bam not in bams:
                    bams.append(bam)
        if bams:
            output.append(
                {
                    "taxon": row.final_name,
                    "coverage": coverage,
                    "bams": bams,
                }
            )
        audit.append(
            {
                "final_name": row.final_name,
                "n_members": len(members),
                "n_found": len(found),
                "n_missing": len(missing),
                "missing_members": "|".join(missing),
                "n_bams": len(bams),
                "coverage": coverage,
            }
        )
    return (
        pd.DataFrame(output, columns=["taxon", "coverage", "bams"]),
        pd.DataFrame(audit),
    )


def write_taxa_bam_map(frame: pd.DataFrame, path: str | Path) -> Path:
    """Write a merged taxaBamMap in TIGER's tab layout, one BAM per column."""
    target = Path(path)
    with target.open("w") as handle:
        handle.write(
            "Taxa\tCoverage-Of-All-Bams\t"
            "Bams(A list of bams of the taxon, seperated by the delimiter of Tab)\n"
        )
        for row in frame.itertuples():
            bams = [str(bam) for bam in row.bams]
            handle.write(
                "\t".join([str(row.taxon), f"{float(row.coverage):.2f}", *bams])
                + "\n"
            )
    return target


def write_taxa_merge_map(combine_map: pd.DataFrame, path: str | Path) -> Path:
    """Write the TIGER ``-p`` merge map: merged name, ``.``, then its sources."""
    target = Path(path)
    with target.open("w") as handle:
        handle.write("#merged_taxon\tcoverage\tsource_taxa\n")
        for row in combine_map.itertuples():
            members = [name for name in str(row.members).split("|") if name]
            handle.write("\t".join([str(row.final_name), ".", *members]) + "\n")
    return target


# --------------------------------------------------------------------------- #
# final names
# --------------------------------------------------------------------------- #
# These rules are ported unchanged from the v1 builder so a germplasm whose merge
# set did not change keeps exactly the same released name. Renaming a taxon that
# did not change would invalidate every downstream file keyed on it, so the
# naming is deliberately not "improved" here.
ID_PATTERNS = (
    (re.compile(r"^CS_sg_(\d+)_\d+X$"), "CS"),
    (re.compile(r"^([A-Za-z]+)_(\d+)(?:A)?$"), None),
    (re.compile(r"^([A-Za-z]+)(\d+)(?:A)?$"), None),
)
BASE36_DIGITS = "0123456789ABCDEFGHIJKLMNOPQRSTUVWXYZ"
DIGIT_RUN = re.compile(r"(?<![0-9])0*[0-9]{3,}(?![0-9])")
# Names above this length are rewritten in base 36; 24-26 character names are
# accepted as they stand because they stay readable.
BASE36_LIMIT = 30


def split_member(sample: str) -> tuple[str | None, str]:
    """Class prefix and number of a genotype ID (``ABD_0451`` -> ``ABD``, ``0451``)."""
    match = ID_PATTERNS[0][0].match(sample)
    if match:
        return ID_PATTERNS[0][1], match.group(1)
    for pattern, _ in ID_PATTERNS[1:]:
        match = pattern.match(sample)
        if match:
            return match.group(1), match.group(2)
    return None, sample


def grouped_final_name(members: str) -> str:
    """``ABD_0451|ABD_1063|P0361`` -> ``ABD_0451_1063_P0361``.

    Numbers of one class are listed once under a single prefix; ``CS_sg_*``
    samples collapse to ``CS_<year>``; a class with a single member keeps that
    member's own ID (including any trailing ``A``).
    """
    classes: dict[str, list[str]] = {}
    order: list[str] = []
    singles: list[str] = []
    parts_by_class: dict[str, str] = {}
    for sample in members.split("|"):
        prefix, number = split_member(sample)
        if prefix is None:
            singles.append(sample)
            continue
        if prefix not in classes:
            classes[prefix] = []
            order.append(prefix)
            parts_by_class[prefix] = sample
        classes[prefix].append(number)
    parts = []
    for prefix in order:
        numbers = classes[prefix]
        parts.append(
            "_".join([prefix, *numbers]) if len(numbers) > 1 else parts_by_class[prefix]
        )
    return "_".join(parts + singles)


def to_base36(number: int) -> str:
    if number == 0:
        return "0"
    out = ""
    while number:
        number, remainder = divmod(number, 36)
        out = BASE36_DIGITS[remainder] + out
    return out


def compress_to_base36(name: str) -> str:
    """Rewrite zero-padded sample numbers as base 36 (``0451`` -> ``CJ``)."""
    return DIGIT_RUN.sub(lambda match: to_base36(int(match.group(0))), name)


def assign_final_names(
    combine_map: pd.DataFrame,
    *,
    watkins_samc: Mapping[str, str],
) -> pd.DataFrame:
    """Fill ``final_name`` for every row.

    Watkins germplasms take the curated ``watkins_samc`` value - that name is the
    accession's published identifier and must not be regenerated. Everything else
    is named from its members. The result is checked for blanks and duplicates,
    because a blank or repeated ``final_name`` silently drops or double-counts a
    column in the released VCF.
    """
    frame = combine_map.copy()
    names: list[str] = []
    for row in frame.itertuples():
        germplasm = str(row.germplasm_id)
        curated = watkins_samc.get(germplasm, "") if germplasm else ""
        if curated and "Watkins" in str(row.sources):
            names.append(curated)
            continue
        members = [name for name in str(row.members).split("|") if name]
        if len(members) > 1:
            name = grouped_final_name("|".join(members))
            names.append(
                compress_to_base36(name) if len(name) > BASE36_LIMIT else name
            )
        else:
            names.append(members[0] if members else "")
    frame["final_name"] = names
    blank = frame["final_name"].astype(str).str.strip() == ""
    if blank.any():
        raise ValueError(
            f"{int(blank.sum())} rows have no final_name "
            f"(e.g. {frame.loc[blank, 'members'].head(3).tolist()})"
        )
    duplicated = frame["final_name"][frame["final_name"].duplicated()].unique()
    if duplicated.size:
        raise ValueError(
            f"{duplicated.size} duplicate final_name values "
            f"(e.g. {duplicated[:3].tolist()}); merged names collide with a taxon"
        )
    return frame


# --------------------------------------------------------------------------- #
# release assembly
# --------------------------------------------------------------------------- #
PREFIX_LOADERS: tuple[tuple[str, str, Mapping[str, str]], ...] = (
    (
        "curation_germplasm_combine_name_groups.tsv",
        "all.sample.combine_ibs",
        {"wap_pq_combine_names": "WAP", "vmap3_combine_names": "VMap3"},
    ),
    (
        "curation_germplasm_combine_name_groups_ipk_hzau_watkins.tsv",
        "all.sample.combine_ibs_ipk_hzau_watkins",
        {
            "ipk_combine_names": "IPK",
            "hzau_combine_names": "HZAU",
            "watkins_combine_names": "Watkins",
        },
    ),
)


def load_sample_metadata(
    resource_dir: str | Path,
    universe: set[str],
) -> tuple[dict[str, dict[str, str]], dict[str, set[str]], dict[str, str]]:
    """Resolve every curated combine name to a genotype ID.

    Returns ``(names, sources, watkins_samc)``: the descriptive columns per
    sample, the source cohorts each sample belongs to, and the curated Watkins
    final names keyed by germplasm. A name that resolves to neither the plain ID
    nor its trailing-``A`` form is skipped rather than guessed at.
    """
    root = Path(resource_dir)
    names: dict[str, dict[str, str]] = {}
    sources: dict[str, set[str]] = {}
    watkins_samc: dict[str, str] = {}
    for filename, _, columns in PREFIX_LOADERS:
        path = root / filename
        if not path.exists():
            raise FileNotFoundError(f"missing curation table: {path}")
        table = pd.read_csv(path, sep="\t", dtype=str, keep_default_na=False)
        if "watkins_samc" in table.columns:
            for row in table.itertuples(index=False):
                record = row._asdict()
                samc = str(record.get("watkins_samc", "")).strip()
                if samc:
                    watkins_samc[str(record.get("germplasm_id", ""))] = samc
        for row in table.itertuples(index=False):
            record = row._asdict()
            for column, source in columns.items():
                for raw in str(record.get(column, "")).split("|"):
                    name = raw.strip()
                    if not name:
                        continue
                    genotype = (
                        name
                        if name in universe
                        else (f"{name}A" if f"{name}A" in universe else None)
                    )
                    if genotype is None:
                        continue
                    names.setdefault(
                        genotype,
                        {
                            "germplasm_id": str(record.get("germplasm_id", "")),
                            "germplasm_name": str(record.get("germplasm_name", "")),
                            "germplasm_name_cn": str(
                                record.get("germplasm_name_cn", "")
                            ),
                        },
                    )
                    sources.setdefault(genotype, set()).add(source)
    return names, sources, watkins_samc


def load_coverage(stats_dir: str | Path, test_set: str = "test_common_inter") -> dict[str, float]:
    """Per-sample coverage from a test set's combine pair summaries."""
    info = Path(stats_dir) / test_set / "info"
    coverage: dict[str, float] = {}
    for _, prefix, _ in PREFIX_LOADERS:
        path = info / f"{prefix}.pairs.tsv"
        if not path.exists():
            continue
        pairs = pd.read_csv(path, sep="\t")
        for subject, value in (("sample1", "coverage1"), ("sample2", "coverage2")):
            if subject not in pairs or value not in pairs:
                continue
            for sample, cov in zip(pairs[subject], pairs[value]):
                if cov == cov:
                    coverage.setdefault(str(sample), float(cov))
    return coverage


def build_v2_release(
    *,
    resource_dir: str | Path,
    stats_dir: str | Path,
    tbm_dir: str | Path,
    taxa_map: str | Path,
    decisions_path: str | Path,
    rule: str = "mismatch<=2",
    subgenomes: Sequence[str] = ("A", "B", "D", "ALL"),
    rules: Mapping[str, Mapping[str, object]] = PLOIDY_GATE,
    coverage_test_set: str = "test_common_inter",
    gate_prefix: str = "all.sample.combine_gate",
    suffix: str = ".v2",
    merge_map_dir: str | Path | None = None,
    taxa_bam_map_dir: str | Path | None = None,
) -> dict[str, Path]:
    """Assemble the release outputs and return the written paths.

    The evidence comes from the identical-run tables of whichever test sets the
    rules name; ``stats_dir`` is the ``stats`` directory that holds them, so the
    caller never builds a per-test-set path.

    ``suffix`` marks the output names. ``".v2"`` writes the parallel set that
    leaves the v1 snapshots intact; an empty string writes the release names
    themselves, i.e. it replaces ``combine_map.tsv`` and
    ``final.<sg>.taxaMergeMap.txt``. One exception is deliberate: with no suffix
    the pair-evaluation audit becomes ``combine_map.pair_decisions.gated.tsv``
    rather than ``combine_map.pair_decisions.tsv``, because the latter is an
    *input* to this function and overwriting it with this function's own output
    would destroy the curation decisions the next run has to read.

    ``merge_map_dir`` and ``taxa_bam_map_dir`` default to ``resource_dir``. They
    are separate because the two families live in different trees: the merge maps
    are repo snapshots beside the combine map, while the taxaBamMaps are the
    vmap4 resource files under ``00data/05taxaBamMap``.
    """
    root = Path(resource_dir)
    stats = Path(stats_dir)
    test_sets = sorted({str(rule_spec["test_set"]) for rule_spec in rules.values()})
    evidence = load_gate_evidence(
        {
            name: stats
            / name
            / "info"
            / f"{gate_prefix}.ibs1_runs.per_pair.tsv"
            for name in test_sets
        },
        rules=rules,
        rule=rule,
    )

    decisions = pd.read_csv(decisions_path, sep="\t", dtype=str, keep_default_na=False)
    decisions["hom_ibs"] = pd.to_numeric(decisions["hom_ibs"], errors="coerce")
    decisions["merges"] = decisions["merges"].astype(str).str.lower().isin(
        {"true", "1"}
    )
    pairs = evaluate_pairs_v2(decisions, evidence, rules=rules)

    universe = read_taxa_map(taxa_map)
    names, sources, watkins_samc = load_sample_metadata(root, set(universe))
    coverage = load_coverage(stats, coverage_test_set)

    combine_map = build_combine_map_v2(
        pairs,
        taxa_map=taxa_map,
        source_by_sample=sources,
        name_by_sample=names,
        coverage_by_sample=coverage,
    )
    combine_map = assign_final_names(combine_map, watkins_samc=watkins_samc)

    merge_root = Path(merge_map_dir) if merge_map_dir is not None else root
    bam_root = Path(taxa_bam_map_dir) if taxa_bam_map_dir is not None else root
    merge_root.mkdir(parents=True, exist_ok=True)
    bam_root.mkdir(parents=True, exist_ok=True)

    written: dict[str, Path] = {}
    written["pair_decisions"] = root / (
        f"combine_map.pair_decisions{suffix}.tsv"
        if suffix
        else "combine_map.pair_decisions.gated.tsv"
    )
    pairs.to_csv(written["pair_decisions"], sep="\t", index=False, float_format="%.6f")
    written["summary"] = root / f"combine_map{suffix}.gate_summary.tsv"
    gate_summary(pairs).to_csv(written["summary"], sep="\t", index=False)
    written["combine_map"] = root / f"combine_map{suffix}.tsv"
    combine_map.to_csv(written["combine_map"], sep="\t", index=False)

    tbm_root = Path(tbm_dir)
    for subgenome in subgenomes:
        tbm_path = tbm_root / f"final.{subgenome}.taxaBamMap.txt"
        if not tbm_path.exists():
            raise FileNotFoundError(f"missing taxaBamMap: {tbm_path}")
        # Both outputs are built from the same sub-genome subset, so the merge map
        # and the BAM map list exactly the same taxa. Building them from the full
        # ALL map would put D-only sources in the A merge table, which TIGER
        # rejects when it scans an A chromosome.
        #
        # The read happens before this subgenome's write, so an unsuffixed run may
        # replace `final.<sg>.taxaBamMap.txt` in place: each iteration consumes its
        # own input, and the ALL input was already read above.
        sub_map = subset_combine_map_for_subgenome(
            combine_map, read_taxa_map(tbm_path)
        )
        written[f"merge_map_{subgenome}"] = write_taxa_merge_map(
            sub_map, merge_root / f"final.{subgenome}.taxaMergeMap{suffix}.txt"
        )
        merged, audit = build_merged_taxa_bam_map(
            tbm_path, sub_map, require_all_members=True
        )
        written[f"taxa_bam_map_{subgenome}"] = write_taxa_bam_map(
            merged, bam_root / f"final.{subgenome}.taxaBamMap{suffix}.txt"
        )
        audit.to_csv(
            bam_root / f"final.{subgenome}.taxaBamMap{suffix}.audit.tsv",
            sep="\t",
            index=False,
        )
    return written
