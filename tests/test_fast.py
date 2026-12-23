import unittest, tempfile
from pathlib import Path
from unittest.mock import patch
import numpy as np
import pandas as pd
from vaxscope.cli import example, main
from vaxscope.fast import evaluate

class FixedRecipe(unittest.TestCase):
    def test_holdout(self):
        d = example()
        def predictions():
            with tempfile.TemporaryDirectory() as out:
                evaluate(d, out, axis='virus')
                p = pd.read_csv(Path(out)/'predictions.csv')
                self.assertEqual(len(p),len(d))
                self.assertTrue(p.blend.between(0,1).all())
                np.testing.assert_allclose(p.blend, (p.clinical+p.joint)/2)
                return p[p.held_out=='V0'].blend
        a = predictions()
        d.loc[d.virus=='V0','target'] = 1 - d.loc[d.virus=='V0','target']
        np.testing.assert_allclose(a,predictions())

    def test_linear(self):
        with tempfile.TemporaryDirectory() as out:
            summary=evaluate(example(),out,task='regression',trees=False)
            self.assertTrue(np.isfinite(summary.mae).all())

    def test_cli_fast(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            csv = root / 'demo.csv'
            example().to_csv(csv, index=False)
            for name, extra in [
                ('fast', []),
                ('linear', ['--linear-only', '--task', 'regression']),
                ('anchored', ['--task', 'regression', '--anchor', 'clinical__baseline']),
            ]:
                out = root / name
                with patch('sys.argv', ['vaxscope', 'fast', str(csv), '--out', str(out), *extra]):
                    main()
                self.assertTrue((out / 'benchmark.csv').exists())
                self.assertTrue((out / 'timing_and_modules.csv').exists())
                self.assertTrue((out / 'run.json').exists())

    def test_version_flag(self):
        with patch('sys.argv', ['vaxscope', '--version']):
            with self.assertRaises(SystemExit) as ctx:
                main()
            self.assertEqual(ctx.exception.code, 0)

    def test_anchor_holdout_and_validation(self):
        d = example()
        d['target'] = d['clinical__baseline'] + 1.5 + 0.3 * d['module__M0']
        with tempfile.TemporaryDirectory() as out:
            s = evaluate(d, out, task='regression', anchor='clinical__baseline')
            self.assertTrue(np.isfinite(s.mae).all())
        with tempfile.TemporaryDirectory() as out:
            with self.assertRaises(ValueError):
                evaluate(d, out, task='classification', anchor='clinical__baseline')
