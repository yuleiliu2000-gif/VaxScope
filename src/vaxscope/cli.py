from pathlib import Path
import argparse
import numpy as np
import pandas as pd
from . import __version__
from .core import run, AXES
from .biology import score, enrich


def example():
    rng = np.random.default_rng(42)
    parts = []
    for i in range(6):
        n = 24
        target = rng.permutation([0, 1] * 12)
        d = pd.DataFrame(
            {
                "id": [f"demo-{i}-{j}" for j in range(n)],
                "study": f"S{i+1}",
                "virus": f"V{i%3}",
                "assay_platform": f"A{i%2}",
                "vaccine_platform": f"P{i//2}",
                "assay": "mock",
                "tissue": "PBMC",
                "endpoint": "DEMO_only",
                "label_source": "synthetic",
                "predict_day": 7,
                "outcome_day": 28,
                "target": target,
                "clinical__age": rng.integers(20, 70, n),
                "clinical__baseline": rng.normal(size=n),
            }
        )
        for j in range(16):
            d[f"module__M{j}"] = rng.normal(size=n) + (target * 0.55 if j < 3 else 0)
        d["ref__mock"] = d.module__M0
        parts.append(d)
    return pd.concat(parts, ignore_index=True)


def main():
    parser = argparse.ArgumentParser(description="VaxScope research benchmarks")
    parser.add_argument(
        "--version", action="version", version=f"%(prog)s {__version__}"
    )
    subs = parser.add_subparsers(dest="cmd", required=True)
    for name in ("demo", "benchmark", "fast", "score", "evidence"):
        p = subs.add_parser(name)
        p.add_argument("--out", type=Path, required=True)
        if name in ("benchmark", "demo", "fast"):
            if name in ("benchmark", "fast"):
                p.add_argument("csv")
                p.add_argument(
                    "--task",
                    choices=["classification", "regression"],
                    default="classification",
                )
            p.add_argument("--axis", choices=AXES, default="study")
            if name == "fast":
                p.add_argument("--linear-only", action="store_true")
                p.add_argument("--anchor", default=None)
            else:
                p.add_argument(
                    "--learners", default="logit,lda" if name == "demo" else "all"
                )
            p.add_argument("--k", type=int, default=10)
            p.add_argument("--seed", type=int, default=42)
        else:
            p.add_argument("--modules", required=True)
            if name == "score":
                p.add_argument(
                    "--baseline", help="Optional baseline for paired rank changes"
                )
                p.add_argument("--followup", required=True)
                p.add_argument("--min-coverage", type=float, default=0.6)
            else:
                p.add_argument("--evidence", required=True)
    from . import engine, omics, prep, rna

    omics.register(subs)
    rna.register(subs)
    prep.register(subs)
    engine.register(subs)
    a = parser.parse_args()
    if a.out.exists() and (not a.out.is_dir() or any(a.out.iterdir())):
        parser.error("Choose a new or empty output directory")
    a.out.mkdir(exist_ok=True, parents=True)

    def read(path):
        return pd.read_csv(
            path, dtype={x: str for x in ["id", "study", "module", "gene", *AXES]}
        )

    try:
        if a.cmd == "rna":
            print(rna.run(read(a.csv), a).round(5))
            return
        if a.cmd == "omics":
            omics.run(a)
            return
        if a.cmd == "prep":
            print(prep.run(a))
            return
        if a.cmd in ("fit", "predict"):
            engine.run_cli(a, read)
            return
        if a.cmd in ("demo", "benchmark", "fast"):
            d = example() if a.cmd == "demo" else read(a.csv)
            if a.cmd == "demo":
                d.to_csv(a.out / "synthetic.csv", index=False)
            if "label_source" in d and (d.label_source == "synthetic").any():
                print("SYNTHETIC DATA — software test only")
            if a.cmd == "fast":
                from .fast import evaluate

                print(
                    evaluate(
                        d,
                        a.out,
                        a.axis,
                        a.task,
                        a.k,
                        a.seed,
                        not a.linear_only,
                        a.anchor,
                    ).round(5)
                )
                return
            summary = run(
                d,
                a.out,
                a.axis,
                getattr(a, "task", "classification"),
                a.learners,
                a.k,
                a.seed,
            )
            print(summary.loc[["clinical", "selected_RNA"]].round(4).to_string())
        elif a.cmd == "score":
            s, q = score(
                read(a.baseline) if a.baseline else None,
                read(a.followup),
                read(a.modules),
                a.min_coverage,
            )
            s.to_csv(a.out / "scores.csv", index=False)
            q.to_csv(a.out / "coverage.csv", index=False)
        else:
            enrich(read(a.modules), read(a.evidence)).to_csv(
                a.out / "enrichment.csv", index=False
            )
    except ImportError as e:
        parser.error(f"Install vaxscope[omics] for optional dependencies: {e}")
    except (ValueError, KeyError, OSError, RuntimeError) as e:
        parser.error(str(e))


if __name__ == "__main__":
    main()
