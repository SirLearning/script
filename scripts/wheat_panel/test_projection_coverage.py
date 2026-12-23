#!/usr/bin/env python3
"""Synthetic tests for the projection inclusion-bias table."""

from __future__ import annotations

import sys
import unittest
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import projection_coverage as v


def base_row(sample, typ, area, evolution, membership=("A", "B", "D"), k10=None):
    k10 = k10 or {}
    row = {"sample": sample, "type": typ, "area_coarse": area,
           "evolution_classified": evolution}
    for sg in v.SUBGENOMES:
        inside = sg in membership
        row[f"in_{sg}"] = "true" if inside else "false"
        row[f"K10_{sg}"] = k10.get(sg, "") if inside else ""
    return row


def baseline_rows():
    return [
        base_row("a", "LR", "East Asia", "LR_EU",
                 k10={"A": "C1", "B": "C1", "D": "C1"}),
        base_row("b", "LR", "Europe", "LR_EU",
                 k10={"A": "C2", "B": "C2", "D": "C2"}),
        base_row("g", "LR", "East Asia", "LR_EA", membership=("A", "B"),
                 k10={"A": "C1", "B": "C1"}),
        base_row("h", "LR", "Europe", "LR_EU",
                 k10={"A": "C2", "B": "C2", "D": "C2"}),
        base_row("c", "CL", "East Asia", "Cultivar (CL)",
                 k10={"A": "C1", "B": "C2", "D": "C1"}),
        base_row("d", "CL", "Europe", "Cultivar (CL)",
                 k10={"A": "C2", "B": "C1", "D": "C2"}),
        base_row("e", "Other", "No data", "Other hexaploids",
                 k10={"A": "C1", "B": "C1", "D": "C1"}),
        base_row("f", "Other", "Unassigned", "Other hexaploids",
                 k10={"A": "C1", "B": "C1", "D": "C1"}),
    ]


def old_target_rows():
    old = [("a", "LR", "East Asia"), ("b", "LR", "Europe"),
           ("c", "CL", "East Asia"), ("g", "LR", "East Asia")]
    return [{"sample": s, "in_baseline": "true", "old_type": t, "old_area": a,
             "new_type": t, "new_area_coarse": a} for s, t, a in old]


def ledger_rows():
    data = {
        "a": ("LR", "East Asia", "compA", "true"),
        "b": ("LR", "Europe", "compB", "true"),
        "g": ("LR", "East Asia", "compA", "true"),
        "h": ("LR", "Europe", "compC", "false"),
        "c": ("CL", "East Asia", "compA", "true"),
        "d": ("CL", "Europe", "compC", "false"),
        "e": ("Other", "No data", "", "false"),
        "f": ("Other", "Unassigned", "", "false"),
    }
    return [{"sample": s, "type": t, "area": a, "component_05": comp,
             "prior_1A_projected": prior}
            for s, (t, a, comp, prior) in data.items()]


def meta_rows():
    rows = [{"sample": row["sample"], "area_coarse": row["area_coarse"],
             "evolution_classified": row["evolution_classified"]}
            for row in baseline_rows()]
    rows.append({"sample": "meta_extra", "area_coarse": "Europe",
                 "evolution_classified": "LR_EU"})
    return rows


def info_by_sg():
    out = {}
    base = {row["sample"]: row for row in baseline_rows()}
    area_override = {"a": "No data", "c": "No data"}
    evo_override = {"a": "unsure (no biological status)"}
    for sg in v.SUBGENOMES:
        rows = []
        for sample, row in base.items():
            inside = row[f"in_{sg}"] == "true"
            admix = row[f"K10_{sg}"] if inside else "not_clustered"
            if sg == "A" and sample == "a":
                admix = "C9"  # deliberate single cluster-label conflict
            rows.append({
                "sample": sample,
                "area_coarse": area_override.get(sample, row["area_coarse"]),
                "evolution_classified": evo_override.get(sample, row["evolution_classified"]),
                "admix_cluster": admix,
            })
        rows.append({"sample": "meta_extra", "area_coarse": "Europe",
                     "evolution_classified": "LR_EU", "admix_cluster": "not_clustered"})
        out[sg] = rows
    return out


class FixtureMixin:
    def setUp(self):
        self.baseline = v.validate_baseline(baseline_rows())
        self.old = v.validate_old_targets(old_target_rows(), self.baseline)
        self.ledger = v.validate_ledger(ledger_rows())
        self.meta = v.validate_metadata(meta_rows())
        self.info = {sg: v.validate_info(rows) for sg, rows in info_by_sg().items()}
        self.identity = v.verify_identity(
            self.baseline, self.old, self.ledger, self.meta, self.info)
        self.area = v.build_area_table(self.baseline, self.old, self.ledger)
        self.k10 = v.build_k10_table(self.baseline, self.old, self.ledger)
        self.conflicts = v.info_conflicts(self.baseline, self.old, self.info)


class ValidationTest(FixtureMixin, unittest.TestCase):
    def test_baseline_duplicate_and_type(self):
        rows = baseline_rows()
        rows.append(dict(rows[0]))
        with self.assertRaises(ValueError):
            v.validate_baseline(rows)
        rows = baseline_rows()
        rows[0]["type"] = "Other-ish"
        with self.assertRaises(ValueError):
            v.validate_baseline(rows)
        self.assertEqual(len(self.baseline), 8)

    def test_old_target_missing_and_duplicate(self):
        rows = old_target_rows()
        rows[0]["sample"] = "not_in_baseline"
        with self.assertRaises(ValueError):
            v.validate_old_targets(rows, self.baseline)
        rows = old_target_rows()
        rows.append(dict(rows[0]))
        with self.assertRaises(ValueError):
            v.validate_old_targets(rows, self.baseline)

    def test_ledger_duplicate_and_missing_baseline(self):
        rows = ledger_rows()
        rows.append(dict(rows[0]))
        with self.assertRaises(ValueError):
            v.validate_ledger(rows)
        ledger = v.validate_ledger(ledger_rows())
        del ledger["h"]
        with self.assertRaises(ValueError):
            v.verify_identity(self.baseline, self.old, ledger, self.meta, self.info)

    def test_old_missing_from_ledger_prior(self):
        ledger = dict(self.ledger)
        ledger["h"] = dict(ledger["h"])
        ledger["h"]["prior_1A_projected"] = "true"
        with self.assertRaises(ValueError):
            v.verify_identity(self.baseline, self.old, ledger, self.meta, self.info)

    def test_output_dir_refuses_existing(self):
        with self.assertRaises(FileExistsError):
            v.prepare_output_dir(Path(__file__).resolve().parent)


class IdentityTest(FixtureMixin, unittest.TestCase):
    def test_identity_counts_and_metadata_extra(self):
        self.assertEqual(self.identity["baseline_samples"], 8)
        self.assertEqual(self.identity["old_targets"], 4)
        self.assertEqual(self.identity["ledger_rows"], 8)
        self.assertEqual(self.identity["ledger_prior_1A_projected"], 4)
        self.assertTrue(self.identity["old_set_matches_ledger"])
        self.assertEqual(self.identity["ledger_type_mismatches"], 0)
        self.assertEqual(self.identity["ledger_area_mismatches"], 0)
        self.assertEqual(self.identity["old_type_mismatches"], 0)
        self.assertEqual(self.identity["old_area_mismatches"], 0)
        self.assertEqual(self.identity["old_in_16run"], 4)
        self.assertEqual(self.identity["old_in_20run_info"], 4)

    def test_ledger_label_mismatch_raises(self):
        ledger = dict(self.ledger)
        ledger["b"] = dict(ledger["b"])
        ledger["b"]["area"] = "East Asia"
        with self.assertRaises(ValueError):
            v.verify_identity(self.baseline, self.old, ledger, self.meta, self.info)


class AreaTableTest(FixtureMixin, unittest.TestCase):
    def row(self, typ, area):
        for item in self.area:
            if item["type"] == typ and item["area_coarse"] == area:
                return item
        raise AssertionError((typ, area))

    def test_counts_coverage_and_shares(self):
        lr = self.row("LR", "All")
        self.assertEqual((lr["baseline_n"], lr["old_n"]), (4, 3))
        self.assertEqual(lr["coverage_numerator"], "3")
        self.assertEqual(lr["coverage_denominator"], "4")
        self.assertEqual(lr["coverage_pct"], "75.00")
        self.assertEqual((lr["components_baseline"], lr["components_old"]), (3, 2))
        self.assertEqual(lr["component_coverage_pct"], "66.67")

        ea = self.row("LR", "East Asia")
        self.assertEqual((ea["baseline_n"], ea["old_n"]), (2, 2))
        self.assertEqual(ea["baseline_share_pct"], "50.00")
        self.assertEqual(ea["old_share_pct"], "66.67")
        self.assertEqual(ea["share_delta_pp"], "16.67")
        self.assertEqual(ea["component_coverage_pct"], "100.00")

        eu_cl = self.row("CL", "Europe")
        self.assertEqual((eu_cl["baseline_n"], eu_cl["old_n"]), (1, 0))
        self.assertEqual(eu_cl["coverage_pct"], "0.00")
        self.assertEqual(eu_cl["baseline_share_pct"], "50.00")
        self.assertEqual(eu_cl["old_share_pct"], "0.00")
        self.assertEqual(eu_cl["share_delta_pp"], "-50.00")
        self.assertEqual(eu_cl["component_coverage_pct"], "0.00")

        self.assertEqual(self.row("LR", "All")["baseline_share_pct"], "")
        self.assertEqual(self.row("LR", "All")["old_share_pct"], "")
        self.assertEqual(self.row("LR", "All")["share_delta_pp"], "")

    def test_other_is_independent_and_categories_stay_separate(self):
        other = self.row("Other", "All")
        self.assertEqual((other["baseline_n"], other["old_n"]), (2, 0))
        self.assertEqual(other["coverage_numerator"], "")
        self.assertEqual(other["coverage_pct"], "")
        self.assertEqual(other["components_baseline"], 0)
        self.assertEqual(self.row("Other", "No data")["baseline_n"], 1)
        self.assertEqual(self.row("Other", "Unassigned")["baseline_n"], 1)
        self.assertNotEqual(self.row("Other", "No data"), self.row("Other", "Unassigned"))
        combo = self.row("LR+CL", "All")
        self.assertEqual((combo["baseline_n"], combo["old_n"]), (6, 4))
        self.assertEqual((combo["components_baseline"], combo["components_old"]), (3, 2))
        self.assertEqual(self.row("LR+CL", "All")["component_coverage_pct"], "66.67")

    def test_components_not_summed_across_groups(self):
        # compA is shared by LR and CL; summing would give 3 + 2 = 5 for LR+CL.
        self.assertEqual(self.row("LR", "All")["components_baseline"], 3)
        self.assertEqual(self.row("CL", "All")["components_baseline"], 2)
        self.assertEqual(self.row("LR+CL", "All")["components_baseline"], 3)

    def test_empty_denominator_is_blank(self):
        self.assertEqual(v.ratio_pct(0, 0), "")
        self.assertEqual(v.ratio_pct(0, 5), "0.00")
        # All synthetic samples use C1/C2; C3 has an empty denominator.
        c3 = next(row for row in self.k10
                  if row["subgenome"] == "A" and row["K10"] == "C3"
                  and row["type"] == "LR")
        self.assertEqual((c3["baseline_n"], c3["old_n"]), (0, 0))
        self.assertEqual(c3["coverage_pct"], "")
        self.assertEqual(c3["component_coverage_pct"], "")


class K10TableTest(FixtureMixin, unittest.TestCase):
    def row(self, sg, k10, typ):
        for item in self.k10:
            if (item["subgenome"], item["K10"], item["type"]) == (sg, k10, typ):
                return item
        raise AssertionError((sg, k10, typ))

    def test_per_subgenome_k10(self):
        a = self.row("A", "C1", "LR")
        self.assertEqual((a["baseline_n"], a["old_n"]), (2, 2))
        self.assertEqual(a["coverage_pct"], "100.00")
        self.assertEqual(a["baseline_share_pct"], "50.00")
        self.assertEqual(a["old_share_pct"], "66.67")
        d = self.row("D", "C2", "LR")
        self.assertEqual((d["baseline_n"], d["old_n"]), (2, 1))
        self.assertEqual(d["coverage_pct"], "50.00")
        self.assertEqual(d["components_baseline"], 2)
        self.assertEqual((self.row("D", "C1", "LR")["baseline_n"],
                          self.row("D", "C1", "LR")["old_n"]), (1, 1))
        # g is absent from D, so D LR totals are a, b, h.
        dall = self.row("D", "All", "LR")
        self.assertEqual((dall["baseline_n"], dall["old_n"]), (3, 2))
        self.assertEqual(self.row("D", "All", "LR")["old_share_pct"], "")
        self.assertEqual(self.row("A", "C3", "CL")["coverage_pct"], "")


class InfoConflictTest(FixtureMixin, unittest.TestCase):
    def row(self, field, scope):
        for item in self.conflicts:
            if item["field"] == field and item["scope"] == scope:
                return item
        raise AssertionError((field, scope))

    def test_region_and_evolution_conflicts(self):
        all_area = self.row("area_coarse", "all_v4")
        self.assertEqual((all_area["n"], all_area["match"], all_area["conflict"]), (8, 6, 2))
        self.assertEqual((all_area["info_missing"], all_area["canonical_missing"]), (3, 1))
        old_area = self.row("area_coarse", "old_2555")
        self.assertEqual((old_area["n"], old_area["match"], old_area["conflict"]), (4, 2, 2))
        self.assertEqual((old_area["info_missing"], old_area["canonical_missing"]), (2, 0))
        all_evo = self.row("evolution_classified", "all_v4")
        self.assertEqual((all_evo["match"], all_evo["conflict"]), (7, 1))
        old_evo = self.row("evolution_classified", "old_2555")
        self.assertEqual((old_evo["match"], old_evo["conflict"]), (3, 1))

    def test_k10_cluster_conflicts_in_subgenome_scope(self):
        a_all = self.row("admix_cluster_A", "all_v4_in_A")
        self.assertEqual((a_all["n"], a_all["match"], a_all["conflict"]), (8, 7, 1))
        a_old = self.row("admix_cluster_A", "old_2555_in_A")
        self.assertEqual((a_old["n"], a_old["match"], a_old["conflict"]), (4, 3, 1))
        d_all = self.row("admix_cluster_D", "all_v4_in_D")
        self.assertEqual((d_all["n"], d_all["conflict"]), (7, 0))
        d_old = self.row("admix_cluster_D", "old_2555_in_D")
        self.assertEqual((d_old["n"], d_old["conflict"]), (3, 0))


class AcceptanceTest(unittest.TestCase):
    def valid_summary(self):
        return {
            "baseline": {"total": 5704},
            "acceptance": {
                "East Asia CL": {"old": 379, "baseline": 768},
                "Europe CL": {"old": 352, "baseline": 423},
                "LR": {"old": 1539, "baseline": 1964},
                "CL": {"old": 1016, "baseline": 1576},
                "LR+CL": {"old": 2555, "baseline": 3540},
            },
            "identity": {
                "old_targets": 2555,
                "old_set_matches_ledger": True,
                "ledger_type_mismatches": 0,
                "ledger_area_mismatches": 0,
            },
        }

    def test_sha256_and_acceptance_guard(self):
        self.assertEqual(v.sha256_bytes(b"abc"),
                         "ba7816bf8f01cfea414140de5dae2223b00361a396177a9cb410ff61f20015ad")
        summary = self.valid_summary()
        v.check_acceptance(summary)
        summary["acceptance"]["East Asia CL"]["old"] = 378
        with self.assertRaises(ValueError):
            v.check_acceptance(summary)
        summary = self.valid_summary()
        summary["identity"]["ledger_type_mismatches"] = 1
        with self.assertRaises(ValueError):
            v.check_acceptance(summary)


if __name__ == "__main__":
    unittest.main()
