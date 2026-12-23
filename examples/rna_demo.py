"""Generate a synthetic expression-to-titre exercise for the RNA-only CLI."""

import argparse
from pathlib import Path

import numpy as np
import pandas as pd

parser = argparse.ArgumentParser(description=__doc__)
parser.add_argument("--out", type=Path, required=True)
args = parser.parse_args()
args.out.mkdir(parents=True, exist_ok=False)
rng = np.random.default_rng(42)
n = 120
signal = rng.normal(size=n)
frame = pd.DataFrame(
    {
        "id": [f"synthetic-{i}" for i in range(n)],
        "study": np.repeat(["toy1", "toy2", "toy3", "toy4"], n // 4),
        "endpoint": "synthetic_log2_titre",
        "predict_day": 7,
        "outcome_day": 28,
        "target": 5 + 0.6 * signal + rng.normal(scale=0.6, size=n),
    }
)
for index in range(20):
    frame[f"gene__G{index:02}"] = rng.normal(size=n) + (signal if index < 4 else 0)
frame.to_csv(args.out / "training.csv", index=False)
