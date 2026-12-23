"""End-to-end synthetic check of 8 feature sets x 7 algorithms. Run after install."""

import tempfile
from pathlib import Path
import subprocess
import sys
import numpy as np
import pandas as pd
from vaxscope.cli import example

d = example()
rng = np.random.default_rng(11)
for i in range(12):
    d["panel__B" + str(i)] = d["module__M" + str(i)]
    d["gene__G" + str(i)] = rng.normal(size=len(d))
d["cell__B"] = rng.uniform(0, 1, len(d))
with tempfile.TemporaryDirectory() as directory:
    input_path = Path(directory) / "synthetic.csv"
    d.to_csv(input_path, index=False)
    for axis in ("assay_platform", "vaccine_platform", "virus", "study"):
        dest = Path(directory) / axis
        learners = "all" if axis == "assay_platform" else "logit,lda"
        subprocess.run(
            [
                sys.executable,
                "-m",
                "vaxscope.cli",
                "benchmark",
                str(input_path),
                "--out",
                str(dest),
                "--axis",
                axis,
                "--learners",
                learners,
            ],
            check=True,
        )
        metrics = pd.read_csv(dest / "benchmark.csv")
        count = metrics.model.str.contains("|", regex=False).sum()
        assert count == (56 if learners == "all" else 16)
        assert np.isfinite(metrics.brier).all()
        assert (metrics.groups == d[axis].nunique()).all()
        print(
            axis,
            count,
            "configurations;",
            len(pd.read_csv(dest / "warnings.csv")),
            "warning types",
        )
