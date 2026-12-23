"""Attach eligible module scores by exact participant ID, preserving leading zeros."""
import argparse
from pathlib import Path
import pandas as pd


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("participants", type=Path)
    parser.add_argument("scores", type=Path)
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()
    people, scores = [
        pd.read_csv(path, dtype=str) for path in (args.participants, args.scores)
    ]
    for table in (people, scores):
        if ("id" not in table or table.empty or table.id.isna().any()
                or table.id.duplicated().any()):
            parser.error("Both tables need unique, complete IDs")
    if set(people.id) != set(scores.id):
        parser.error("Participant ID sets differ")
    if not any(c.startswith("module__") for c in scores):
        parser.error("No eligible modules. Check coverage.csv")
    if (set(people) & set(scores)) - {"id"}:
        parser.error("Duplicate columns across inputs")
    joined = people.merge(scores, on="id", validate="one_to_one")
    args.out.parent.mkdir(parents=True, exist_ok=True)
    joined.to_csv(args.out, index=False, mode="x")


if __name__ == "__main__":
    main()
