import unittest
from projection_metrics import training_mapping,wilson,pca_centroids,pca_label


class MetricsTest(unittest.TestCase):
    def test_tie_break_and_unknown_abstention(self):
        rows=[{"area":"Europe","study":"X"},{"area":"East Asia","study":"X"},{"area":"East Asia","study":"Y"},{"area":"Europe","study":"UNKNOWN"}]
        self.assertEqual(training_mapping(rows,"study"),{"X":"Europe","Y":"East Asia"})

    def test_wilson_bounds_and_empty(self):
        lo,hi=wilson(5,10)
        self.assertTrue(0<lo<.5<hi<1)
        self.assertEqual(wilson(0,0),("",""))
        with self.assertRaises(ValueError): wilson(11,10)

    def test_pca_uses_training_centroids_and_abstains_when_missing(self):
        rows=[{"sample":f"s{i}","area":"Europe" if i<4 else "East Asia"} for i in range(8)]
        scores={f"s{i}":(float(i),float(i%3)) for i in range(8)}
        model=pca_centroids(rows,scores)
        self.assertEqual(pca_label(scores["s0"],model),"Europe")
        self.assertEqual(pca_label(scores["s7"],model),"East Asia")
        self.assertIsNone(pca_label(None,model))


if __name__=="__main__": unittest.main()
