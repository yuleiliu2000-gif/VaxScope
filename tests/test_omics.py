from contextlib import redirect_stderr
from importlib.util import find_spec
from io import StringIO
from pathlib import Path
import unittest
import tempfile
from unittest.mock import patch
import numpy as np
import pandas as pd
from scipy.stats import ttest_1samp, false_discovery_control
from vaxscope.cli import main
from examples.omics_demo import prepare


class Molecular(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.root = Path(tmp.name)
        self.demo = self.root / "input"
        self.out = self.root / "out"

    def call(self, *args):
        with patch(
            "sys.argv", ["vaxscope", "omics", "--out", str(self.out), *map(str, args)]
        ):
            main()

    def bad(self, *args):
        with redirect_stderr(StringIO()), self.assertRaises(SystemExit):
            self.call(*args)
        self.assertEqual(list(self.out.glob("*")), [])

    def test_paired_and_bh(self):
        prepare(self.demo)
        self.call(
            "--analyses",
            "differential,enrichment,joint",
            "--paired",
            self.demo / "pairs.csv",
            "--sets",
            self.demo / "sets.csv",
        )
        self.assertFalse(list(self.out.glob("*.pdf")))
        x = pd.read_csv(self.demo / "pairs.csv")
        p = (
            x.assign(delta=x.after - x.before)
            .groupby(["layer", "gene"], sort=False)
            .delta.apply(lambda s: ttest_1samp(s, 0).pvalue)
        )
        y = pd.read_csv(self.out / "effects.csv")
        np.testing.assert_allclose(y.p, p)
        np.testing.assert_allclose(y.q, false_discovery_control(p))
        self.assertEqual(len(pd.read_csv(self.out / "enrichment.csv")), 12)
        self.assertEqual(len(pd.read_csv(self.out / "joint.csv")), 32)
        self.assertEqual(len(pd.read_csv(self.out / "cluster.csv")), 20)

    def test_bad_data_and_panel(self):
        p = self.root / "data.csv"
        for row in ["X,A,1,2", "X,A,1,nan", "X,A,inf,.1", "X,A,0,.2\nX,A,2,.4"]:
            p.write_text("gene,layer,effect,p\n" + row)
            self.bad("--analyses", "differential", "--effects", p)
        self.bad("--analyses", "differential", "--plots", "scatter")
        self.bad("--analyses", "joint", "--plots", "bogus")
        self.bad("--analyses", "differential", "--paired", p)
        self.bad("--analyses", "hic", "--region", "chr1:0-100")

    def test_joint_complete_cases(self):
        p = self.root / "effects.csv"
        p.write_text(
            "gene,layer,effect,p\nA,L,1,.2\nB,L,-1,.2\nC,L,-2,.3\nD,L,3,.1\nA,M,-1,.1\nB,M,1,.1\nC,M,2,.1"
        )
        self.call("--analyses", "joint", "--effects", p)
        self.assertEqual(
            pd.read_csv(self.out / "correlations.csv").iloc[0].spearman, -1
        )
        self.assertEqual(set(pd.read_csv(self.out / "joint.csv").gene), set("ABC"))

    @unittest.skipUnless(find_spec("matplotlib"), "plots extra")
    def test_plot_selection(self):
        prepare(self.demo)
        self.call(
            "--analyses",
            "differential,joint",
            "--paired",
            self.demo / "pairs.csv",
            "--plots",
            "cluster",
            "--formats",
            "png,svg",
        )
        self.assertEqual(
            {
                p.name
                for p in self.out.iterdir()
                if p.suffix in (".png", ".svg", ".pdf")
            },
            {"cluster.svg", "cluster.png"},
        )

    @unittest.skipUnless(
        all(find_spec(p) for p in ["hictkpy", "pyBigWig", "pyarrow", "matplotlib"]),
        "genomics extras",
    )
    def test_genome_roundtrip(self):
        prepare(self.demo, True)
        args = [
            "--hic",
            self.demo / "demo.hic",
            "--region",
            "chrDemo:0-40000",
            "--resolution",
            1000,
        ]
        self.bad("--analyses", "hic", "--assembly", "hg19", *args)
        self.bad(
            "--analyses",
            "hic",
            "--assembly",
            "mock",
            *args,
            "--region",
            "chrDemo:1-10000",
        )
        self.call(
            "--analyses",
            "browser,profile,hic",
            "--assembly",
            "mock",
            *args,
            "--track",
            f"ATAC={self.demo}/ATAC.bw",
            "--sites",
            self.demo / "sites.csv",
            "--plots",
            "all",
        )
        m = pd.read_csv(self.out / "contacts.csv", index_col=0)
        self.assertEqual(m.shape, (40, 40))
        np.testing.assert_array_equal(m, m.T)
        self.assertEqual(len(list(self.out.glob("*.pdf"))), 3)
        import pyBigWig

        with pyBigWig.open(str(self.demo / "ATAC.bw")) as bw:
            rev = bw.stats("chrDemo", 3001, 7001, nBins=80, exact=True)[::-1]
        np.testing.assert_allclose(
            pd.read_csv(self.out / "profiles.csv").iloc[1, 2:].astype(float), rev
        )
