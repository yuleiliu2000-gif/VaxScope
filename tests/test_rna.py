import unittest
import numpy as np
import pandas as pd
from vaxscope.rna import evaluate, ranking_auc
from vaxscope.biology import score


class RNAOnlyTest(unittest.TestCase):
    def setUp(self):
        rng = np.random.default_rng(13)
        self.y = rng.normal(size=36)
        self.df = pd.DataFrame(
            dict(
                id=range(36),
                study=np.repeat(["A", "B", "C"], 12),
                endpoint="HAI",
                predict_day=7,
                outcome_day=28,
                target=self.y,
                module__M1=self.y + rng.normal(size=36),
                module__M2=rng.normal(size=36),
            )
        )

    def test_excludes_clinical_and_held_out_labels(self):
        old = evaluate(self.df)
        other = self.df.assign(clinical__leak=self.y)
        idx = other.study.eq("B")
        other.loc[idx, "target"] += 200
        new = evaluate(other)
        p, q = (r[0].query("fold=='B'") for r in (old, new))
        np.testing.assert_allclose(p.vaxscope_rna, q.vaxscope_rna)
        self.assertEqual(len(old[0]), 36)

    def test_repeated_within_and_single_visit_score(self):
        pred, *_ = evaluate(self.df.assign(study="A"), axis="within", repeats=2)
        self.assertEqual(len(pred), 72)
        s, _ = score(
            None,
            pd.DataFrame({"id": ["X"], "A": [2], "B": [4]}),
            pd.DataFrame({"module": ["M"], "gene": ["A"]}),
        )
        self.assertAlmostEqual(s["module__M"].iloc[0], 0.5)

    def test_ranking_auc_uses_averaged_repeats_and_median_split(self):
        pred, *_ = evaluate(self.df.assign(study="A"), axis="within", repeats=2)
        auc = ranking_auc(pred, "vaxscope_rna")
        self.assertTrue(0 <= auc <= 1)
        constant = pred.assign(vaxscope_rna=0)
        self.assertTrue(np.isnan(ranking_auc(constant, "vaxscope_rna")))
