import unittest, tempfile
from pathlib import Path
import pandas as pd
from vaxscope.core import run, splits, check, AXES
from vaxscope.cli import example
from vaxscope.biology import score, enrich


class Tests(unittest.TestCase):
    def test_domains(self):
        d = example()
        for axis in AXES:
            check(d, axis, True)
            for _, tr, te in splits(d, axis):
                self.assertFalse(set(d.study[tr]) & set(d.study[te]))
                self.assertFalse(set(d[axis][tr]) & set(d[axis][te]))

    def test_outer_labels_do_not_affect_prediction(self):
        d = example()

        def evaluate():
            with tempfile.TemporaryDirectory() as o:
                run(d, o, axis="virus", learners="logit,nb", k=3)
                p = pd.read_csv(Path(o) / "predictions.csv")
                p = p[p.model == "selected_RNA"]
                self.assertEqual(p.id.nunique(), len(d))
                self.assertEqual(len(p), len(d))
                return p[p.held_out == "V0"].prediction.tolist()

        first = evaluate()
        mask = d.virus == "V0"
        d.loc[mask, "target"] = 1 - d.loc[mask, "target"]
        self.assertEqual(first, evaluate())

    def test_invalid(self):
        for key, value in [
            ("id", "same"),
            ("predict_day", 28),
            ("label_source", "rna"),
            ("target", 1),
        ]:
            with self.assertRaises(ValueError):
                check(example().assign(**{key: value}), "study", True)

    def test_score_and_enrich(self):
        a = pd.DataFrame(dict(id=["a", "b"], X=[1, 2], Y=[2, 1]))
        b = pd.DataFrame(dict(id=["b", "a"], X=[1, 2], Y=[2, 1]))
        g = pd.DataFrame(dict(module=["M", "N"], gene=["X", "Z"]))
        s, q = score(a, b, g)
        self.assertEqual(s.module__M.tolist(), [0.5, -0.5])
        self.assertNotIn("module__N", s)
        e = pd.DataFrame(
            dict(modality="ATAC", contrast="T", gene=["X", "Y"], hit=[1, 0])
        )
        self.assertAlmostEqual(enrich(g, e).iloc[0].q, 0.5)
        with self.assertRaises(ValueError):
            enrich(g, e.iloc[:1])

    def test_regression(self):
        d = example()
        d["target"] = d["clinical__age"] * 0.05 + d.target
        for j in range(4):
            d["gene__" + str(j)] = d["module__M" + str(j)]
        with tempfile.TemporaryDirectory() as o:
            summary = run(
                d, o, axis="assay_platform", task="regression", learners="ridge"
            )
            self.assertIn("mae", summary)
            self.assertIn("pca", summary.index)
