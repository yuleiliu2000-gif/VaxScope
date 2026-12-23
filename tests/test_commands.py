"""File-based score and evidence smoke tests with synthetic data only."""

from pathlib import Path
from tempfile import TemporaryDirectory
from unittest import TestCase
from unittest.mock import patch
import pandas as pd
from vaxscope.cli import main


class CommandTest(TestCase):
    def test_tables(self):
        with TemporaryDirectory() as tmp:
            folder = Path(tmp)
            files = {
                "d0": "id,A,B,C\n01,0,1,2\n02,2,1,0\n",
                "d7": "id,A,B,C\n02,1,2,0\n01,2,1,0\n",
                "sets": "module,gene\nM,A\nM,B\nN,C\n",
            }
            for k, s in files.items():
                (folder / k).write_text(s)

            def invoke(command, extra):
                with patch(
                    "sys.argv",
                    [
                        "vaxscope",
                        command,
                        "--modules",
                        str(folder / "sets"),
                        "--out",
                        str(folder / command),
                        *extra,
                    ],
                ):
                    main()

            invoke(
                "score",
                ["--baseline", str(folder / "d0"), "--followup", str(folder / "d7")],
            )
            df = pd.read_csv(folder / "score" / "scores.csv", dtype={"id": str})
            self.assertEqual(df.id.to_list(), ["01", "02"])
            self.assertAlmostEqual(df.module__M[0], 1 / 3)
            assays = ["ATAC", "ChIP", "IF", "scRNA", "bulkRNA"]
            evidence = "modality,contrast,gene,hit\n" + "".join(
                f"{a},test,{g},{int(g=='A')}\n" for a in assays for g in "ABC"
            )
            (folder / "e").write_text(evidence)
            invoke("evidence", ["--evidence", str(folder / "e")])
            df = pd.read_csv(folder / "evidence" / "enrichment.csv")
            self.assertEqual(len(df), 10)
            self.assertTrue(df.q.between(0, 1).all())
