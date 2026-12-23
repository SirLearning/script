import sys
import unittest
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))

import v4_panel_coverage as v  # noqa: E402


def meta(sample, evolution="Cultivar (CL)", area="East Asia", population="WAP", ploidy="AABBDD"):
    return {
        "sample": sample,
        "population": population,
        "ploidy_classified": ploidy,
        "evolution_classified": evolution,
        "area_coarse": area,
    }


def inventory(sample, kind="LR", scope="primary_LR_CL", area="East Asia", study="VMap3"):
    return {"sample": sample, "type": kind, "scope": scope, "area_coarse": area, "study": study}


def k10_pc(sample, sg, label="C1"):
    row = {"sample": sample, "subgenome": sg, "K10": label}
    row.update({f"PC{i}": f"{i / 100:.2f}" for i in range(1, 21)})
    return row


def make_psams():
    by_chr = {}
    for n in range(1, 8):
        for sg in "AB":
            by_chr[f"{n}{sg}"] = ["a", "b"]
        by_chr[f"{n}D"] = ["a", "c"]
    return by_chr


class PsamTest(unittest.TestCase):
    def test_duplicate_and_missing_header(self):
        with self.assertRaises(ValueError):
            v.parse_psam(["#IID\tSEX", "a\tNA", "a\tNA"])
        with self.assertRaises(ValueError):
            v.parse_psam(["IID\tSEX", "a\tNA"])
        self.assertEqual(v.parse_psam(["#IID\tSEX", "b\tNA", "a\tNA"]), ["b", "a"])

    def test_chromosome_sets_order_and_missing_group(self):
        by_chr = make_psams()
        got = v.validate_psams(by_chr, ["a", "b", "c"])
        self.assertEqual(got["members"], {"A": ["a", "b"], "B": ["a", "b"], "D": ["a", "c"]})

        broken = dict(by_chr)
        del broken["7D"]
        with self.assertRaises(ValueError):
            v.validate_psams(broken, ["a", "b", "c"])

        broken = dict(by_chr)
        broken["2A"] = ["b", "a"]
        with self.assertRaises(ValueError):
            v.validate_psams(broken, ["a", "b", "c"])

        broken = dict(by_chr)
        broken["1A"] = ["a", "b", "x"]
        with self.assertRaises(ValueError):
            v.validate_psams(broken, ["a", "b", "c"])

        with self.assertRaises(ValueError):
            v.validate_psams(by_chr, ["a", "b", "c", "d"])

    def test_duplicate_universe_rejected(self):
        with self.assertRaises(ValueError):
            v.validate_psams(make_psams(), ["a", "b", "c", "c"])


class Samples32Test(unittest.TestCase):
    def test_range_duplicate_and_bad_subgenome(self):
        good = [k10_pc("a", "A"), k10_pc("b", "D")]
        self.assertEqual(set(v.validate_samples32(good)), {("a", "A"), ("b", "D")})

        bad_pc = k10_pc("a", "A")
        bad_pc["PC7"] = "nan"
        with self.assertRaises(ValueError):
            v.validate_samples32([bad_pc])

        with self.assertRaises(ValueError):
            v.validate_samples32([k10_pc("a", "A"), k10_pc("a", "A")])

        with self.assertRaises(ValueError):
            v.validate_samples32([k10_pc("a", "E")])

        bad_k10 = k10_pc("a", "A")
        bad_k10["K10"] = ""
        with self.assertRaises(ValueError):
            v.validate_samples32([bad_k10])


class BaselineTest(unittest.TestCase):
    def setUp(self):
        self.universe = ["b", "a", "d", "c"]
        self.members = {"A": ["a", "b", "d"], "B": ["a", "b", "d"], "D": ["a", "c", "d"]}
        self.meta = {"a": meta("a"), "b": meta("b", evolution="unsure", area="No data"), "c": meta("c", area="Europe")}
        self.inv = {
            "a": inventory("a", "LR"),
            "b": inventory("b", "CL"),
            "c": inventory("c", "Other", scope="supplementary"),
            "d": inventory("d", "LR"),
        }
        self.s32 = {
            ("a", "A"): k10_pc("a", "A", "C1"),
            ("a", "B"): k10_pc("a", "B", "C2"),
            ("a", "D"): k10_pc("a", "D", "C3"),
            ("b", "A"): k10_pc("b", "A", "C1"),
            ("b", "B"): k10_pc("b", "B", "C1"),
            ("c", "D"): k10_pc("c", "D", "C3"),
            ("d", "A"): k10_pc("d", "A", "C4"),
            ("d", "B"): k10_pc("d", "B", "C4"),
        }

    def test_rows_sorted_kept_and_k10_not_merged(self):
        rows = v.build_baseline(self.universe, self.members, self.meta, self.inv, self.s32)
        self.assertEqual([r["sample"] for r in rows], ["a", "b", "c", "d"])
        self.assertEqual(tuple(rows[0]), v.FULL_COLUMNS)
        by = {r["sample"]: r for r in rows}
        self.assertEqual((by["a"]["K10_A"], by["a"]["K10_B"], by["a"]["K10_D"]), ("C1", "C2", "C3"))
        self.assertEqual(by["b"]["K10_D"], "")
        self.assertEqual(by["c"]["K10_A"], "")
        self.assertEqual(by["d"]["K10_D"], "")
        self.assertEqual(by["d"]["area_coarse"], "")
        self.assertEqual(by["b"]["area_coarse"], "No data")
        self.assertEqual(by["a"]["in_A"] + by["a"]["in_B"] + by["a"]["in_D"], "truetruetrue")
        self.assertEqual(by["c"]["in_A"] + by["c"]["in_B"] + by["c"]["in_D"], "falsefalsetrue")

    def test_coverage_tables_and_missing_category(self):
        rows = v.build_baseline(self.universe, self.members, self.meta, self.inv, self.s32)
        sg = {r["subgenome"]: r for r in v.coverage_by_sg(rows)}
        self.assertEqual((sg["A"]["n"], sg["B"]["n"], sg["D"]["n"]), (3, 3, 3))
        self.assertEqual(sg["common_A_B_D"]["n"], 2)
        self.assertEqual(sg["union_A_B_D"]["n"], 4)
        self.assertEqual((sg["A"]["LR"], sg["A"]["CL"], sg["A"]["Other"]), (2, 1, 0))

        types = {r["type"]: r for r in v.coverage_by_type(rows)}
        self.assertEqual(types["LR"]["n"], 2)
        self.assertEqual(types["LR"]["in_A"], 2)
        self.assertEqual(sum(r["n"] for r in types.values()), 4)

        areas = {r["area_coarse"]: r for r in v.coverage_by_area(rows)}
        self.assertEqual(areas["No data"]["n"], 1)
        self.assertEqual(areas[""]["n"], 1)

        k = {(r["subgenome"], r["K10"]): r for r in v.coverage_by_k10(rows)}
        self.assertEqual(k[("A", "C1")]["n"], 2)
        self.assertEqual(k[("B", "C1")]["n"], 1)
        self.assertEqual(k[("D", "C3")]["n"], 2)
        self.assertNotIn(("common", "C1"), k)

    def test_missing_records_explicit(self):
        rows = v.build_baseline(self.universe, self.members, self.meta, self.inv, self.s32)
        by = {r["sample"]: r for r in rows}
        old = [{"sample": "a", "type": "LR", "split": "train", "area": "East Asia", "study": "VMap3",
                "scope": "primary_LR_CL", "eligible_projection": "true"}]
        recs = v.collect_missing(self.universe, self.members, self.meta, self.inv, self.s32, old, by)
        kinds = {(r["kind"], r["sample"]) for r in recs}
        self.assertIn(("v4_missing_metadata", "d"), kinds)
        self.assertIn(("missing_k10_pc", "d"), kinds)
        self.assertIn(("missing_value", "b"), kinds)

        extra = dict(self.meta)
        extra["z"] = meta("z")
        recs2 = v.collect_missing(self.universe, self.members, extra, self.inv, self.s32, old, by)
        self.assertIn(("source_row_not_in_v4", "z"), {(r["kind"], r["sample"]) for r in recs2})


class OldTargetTest(unittest.TestCase):
    def test_deviation_flags_and_missing_baseline(self):
        baseline = {
            "a": {"sample": "a", "type": "LR", "scope": "primary_LR_CL", "study": "VMap3", "area_coarse": "East Asia",
                  "in_A": "true", "in_B": "true", "in_D": "true"},
            "b": {"sample": "b", "type": "CL", "scope": "primary_LR_CL", "study": "VMap3", "area_coarse": "East Asia",
                  "in_A": "true", "in_B": "true", "in_D": "false"},
            "c": {"sample": "c", "type": "Other", "scope": "supplementary", "study": "IPK", "area_coarse": "Europe",
                  "in_A": "false", "in_B": "false", "in_D": "true"},
        }
        old = [
            {"sample": "a", "type": "LR", "split": "train", "area": "East Asia", "study": "VMap3",
             "scope": "primary_LR_CL", "eligible_projection": "true"},
            {"sample": "b", "type": "LR", "split": "holdout", "area": "East Asia", "study": "VMap3",
             "scope": "primary_LR_CL", "eligible_projection": "true"},
            {"sample": "c", "type": "CL", "split": "tune", "area": "West Asia", "study": "IPK",
             "scope": "primary_LR_CL", "eligible_projection": "true"},
            {"sample": "z", "type": "LR", "split": "train", "area": "East Asia", "study": "VMap3",
             "scope": "primary_LR_CL", "eligible_projection": "true"},
        ]
        rows = {r["sample"]: r for r in v.old_target_deviation(old, baseline)}
        self.assertEqual(rows["a"]["deviation"], "none")
        self.assertEqual(rows["b"]["type_match"], "false")
        self.assertIn("type_mismatch", rows["b"]["deviation"])
        self.assertIn("area_mismatch", rows["c"]["deviation"])
        self.assertEqual(rows["z"]["in_baseline"], "false")
        self.assertIn("missing_from_baseline", rows["z"]["deviation"])
        self.assertEqual(len(rows), 4)

    def test_select_old_targets_rejects_duplicate_ids(self):
        rows = [
            {"sample": "a", "type": "LR", "split": "train", "area": "East Asia", "study": "VMap3",
             "scope": "primary_LR_CL", "eligible_projection": "true"},
            {"sample": "a", "type": "LR", "split": "train", "area": "East Asia", "study": "VMap3",
             "scope": "primary_LR_CL", "eligible_projection": "true"},
        ]
        with self.assertRaises(ValueError):
            v.select_old_targets(rows)


class K10CheckTest(unittest.TestCase):
    def test_bijection_and_conflict(self):
        s32 = {
            ("a", "A"): {"K10": "C1"}, ("b", "A"): {"K10": "C2"}, ("c", "A"): {"K10": "C2"},
            ("a", "B"): {"K10": "C1"}, ("a", "D"): {"K10": "C1"},
        }
        q = {"A": {"a": "C2", "b": "C1", "c": "C1"}, "B": {"a": "C1"}, "D": {"a": "C1"}}
        rows, summary = v.k10_conflict_check(s32, q)
        self.assertTrue(summary["A"]["bijective"])
        self.assertEqual(summary["A"]["sample_conflicts"], 0)
        self.assertEqual(len([r for r in rows if r["subgenome"] == "A"]), 2)

        q["A"]["b"] = "C2"
        rows, summary = v.k10_conflict_check(s32, q)
        self.assertFalse(summary["A"]["bijective"])
        self.assertGreater(summary["A"]["sample_conflicts"], 0)


class AcceptanceTest(unittest.TestCase):
    def test_hash_and_acceptance_guard(self):
        self.assertEqual(v.sha256_bytes(b"abc"),
                         "ba7816bf8f01cfea414140de5dae2223b00361a396177a9cb410ff61f20015ad")
        summary = {
            "baseline": {"total": 5704, "A": 5470, "B": 5470, "D": 5270,
                         "common_A_B_D": 5036, "union_A_B_D": 5704,
                         "types": {"LR": 1964, "CL": 1576, "Other": 2164}},
            "old_targets": {"selected": 2555, "LR": 1539, "CL": 1016},
        }
        v.check_acceptance(summary)
        summary["baseline"]["D"] = 5271
        with self.assertRaises(ValueError):
            v.check_acceptance(summary)


if __name__ == "__main__":
    unittest.main()
