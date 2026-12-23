"""Read-only integration checks against the current bounded 32-line release."""
import collections
import csv
import itertools
import json
import unittest
from pathlib import Path

RUN = Path("/data/home/tusr1/01projects/vmap4/22popstruct.genome/44run_finescale_ibd_pilot/compare_17_33/train32_results_v2")


def table(name):
    with (RUN / name).open(newline="") as f:
        return list(csv.DictReader(f, delimiter="\t"))


class ReleaseTest(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.rows = table("pairwise.tsv")
        cls.matrix = json.loads((RUN / "matrices.json").read_text())
        cls.methods = json.loads((RUN / "method_comparison.json").read_text())
        cls.summary = table("leiden_summary.tsv")
        cls.members = table("leiden_membership.tsv")

    def test_matrix_null_diagonal_and_pairwise_unions(self):
        ids = self.matrix["sample_order"]
        self.assertEqual(len(ids), 32)
        self.assertEqual(len(self.rows), 3 * 2 * 496)
        for chrom in ("chr1A", "chr1B", "chr1D"):
            for method in ("hapibd", "ibdseq"):
                m = self.matrix["matrices"][f"{chrom}_{method}"]
                self.assertEqual(len(m), 32)
                self.assertTrue(all(len(row) == 32 for row in m))
                self.assertTrue(all(m[i][i] is None for i in range(32)))
                rows = {(r["IID1"], r["IID2"]): r for r in self.rows if r["chromosome"] == chrom and r["method"] == method}
                self.assertEqual(len(rows), 496)
                for i, j in itertools.combinations(range(32), 2):
                    self.assertEqual(m[i][j], m[j][i])
                    self.assertEqual(m[i][j], int(rows[(ids[i], ids[j])]["union_bp"]))
                    self.assertGreater(int(rows[(ids[i], ids[j])]["joint_called_markers"]), 0)

    def test_method_intersection_and_zero_union_semantics(self):
        for x in self.methods["results"]:
            by_method = {}
            for method in ("hapibd", "ibdseq"):
                by_method[method] = {(r["IID1"], r["IID2"]): r for r in self.rows if r["chromosome"] == x["chromosome"] and r["method"] == method}
            eligible = set(by_method["hapibd"]) & set(by_method["ibdseq"])
            if x["scope"] != "all":
                eligible = {k for k in eligible if all(by_method[m][k]["touches_step_gt_2cm"] == "False" for m in by_method)}
            calls = [{k for k in eligible if int(by_method[m][k]["union_bp"]) > 0} for m in ("hapibd", "ibdseq")]
            self.assertEqual(x["eligible_pairs"], len(eligible))
            self.assertEqual(x["intersection"], len(calls[0] & calls[1]))
            self.assertEqual(x["union"], len(calls[0] | calls[1]))
            self.assertEqual(x["jaccard"], len(calls[0] & calls[1]) / len(calls[0] | calls[1]) if calls[0] | calls[1] else None)

    def test_leiden_edges_isolates_and_na(self):
        self.assertEqual(len(self.summary), 72)
        self.assertEqual(len(self.members), 72 * 32)
        key = lambda r: (r["chromosome"], r["method"], r["min_union_bp"], r["resolution"], r["seed"])
        groups = collections.defaultdict(list)
        for r in self.members:
            groups[key(r)].append(r)
        for s in self.summary:
            group = groups[key(s)]
            self.assertEqual(len(group), 32)
            candidates = [r for r in self.rows if r["chromosome"] == s["chromosome"] and r["method"] == s["method"] and r["touches_step_gt_2cm"] == "False" and int(r["union_bp"]) >= int(float(s["min_union_bp"]))]
            self.assertEqual(int(s["edges"]), len(candidates))
            self.assertEqual(sum(int(r["degree"]) for r in group), 2 * len(candidates))
            self.assertEqual(int(s["isolates"]), sum(int(r["degree"]) == 0 for r in group))
            self.assertTrue(all((r["community"] == "NA") == (int(r["degree"]) == 0) for r in group))


if __name__ == "__main__":
    unittest.main()
