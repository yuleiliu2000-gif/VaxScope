"""Build paired mock expression and supporting tables from 'vaxscope demo'."""
import argparse
from pathlib import Path
import numpy as np
import pandas as pd


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("demo", type=Path, help="synthetic.csv from vaxscope demo")
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()
    data = pd.read_csv(args.demo, dtype={"id": str})
    if data.empty or not data.label_source.eq("synthetic").all():
        parser.error("Use the built-in synthetic demo only")
    if args.out.exists() and (not args.out.is_dir() or any(args.out.iterdir())):
        parser.error("Choose a new or empty output directory")
    args.out.mkdir(parents=True, exist_ok=True)
    rng = np.random.default_rng(140)
    genes = [f"G{i:02}" for i in range(24)]
    base = rng.normal(size=(len(data), len(genes)))
    follow = base + rng.normal(scale=0.6, size=base.shape)
    follow[:, :4] += data.module__M0.to_numpy()[:, None] * 0.45
    for day, values in [("d0", base), ("d7", follow)]:
        frame = pd.DataFrame(values, columns=genes)
        frame.insert(0, "id", data.id)
        frame.to_csv(args.out / f"{day}.csv", index=False)
    modules = pd.DataFrame({"module": np.repeat(list("ABCDEF"), 4), "gene": genes})
    modules.to_csv(args.out / "modules.csv", index=False)
    pd.DataFrame({"modality": "mock", "contrast": "demo", "gene": genes,
                  "hit": [int(i in (0, 1, 3, 10, 19)) for i in range(len(genes))]}
                 ).to_csv(args.out / "evidence.csv", index=False)
    meta = data.drop(columns=data.filter(regex="^(module|ref)__").columns)
    meta["target"] = (meta.clinical__baseline + 1.5 + 0.3 * data.module__M0
                      + rng.normal(scale=0.25, size=len(data)))
    meta["endpoint"] = "mock_continuous"
    meta.to_csv(args.out / "participants.csv", index=False)


if __name__ == "__main__":
    main()
