"""Predict a continuous antibody outcome from bulk RNA features alone."""

import json
from pathlib import Path

import numpy as np
import pandas as pd
from sklearn.ensemble import ExtraTreesRegressor, RandomForestRegressor
from sklearn.feature_selection import SelectKBest, VarianceThreshold, f_regression
from sklearn.impute import SimpleImputer
from sklearn.linear_model import Ridge
from sklearn.metrics import mean_absolute_error, mean_squared_error, roc_auc_score
from sklearn.model_selection import KFold
from sklearn.pipeline import make_pipeline
from sklearn.preprocessing import StandardScaler
from threadpoolctl import threadpool_limits

from . import __version__
from .core import AXES, splits


def register(commands):
    parser = commands.add_parser("rna", help=__doc__)
    parser.add_argument("csv", help="One endpoint with module__ or gene__ features")
    parser.add_argument("--out", required=True, type=Path)
    parser.add_argument("--axis", choices=(*AXES, "within"), default="study")
    parser.add_argument("--folds", type=int, default=5)
    parser.add_argument("--repeats", type=int, default=1)
    parser.add_argument("--k", type=int, default=10)
    parser.add_argument("--seed", type=int, default=42)


def evaluate(frame, axis="study", folds=5, repeats=1, k=10, seed=42):
    if (
        axis not in (*AXES, "within")
        or not 2 <= folds <= 20
        or not 1 <= repeats <= 20
        or k < 1
    ):
        raise ValueError("Invalid split or feature count")
    if axis != "within" and repeats != 1:
        raise ValueError("Repeated splits are available with --axis within")
    key = "study" if axis == "within" else axis
    required = {"id", "study", key, "target", "endpoint", "predict_day", "outcome_day"}
    if required - set(frame):
        raise ValueError(f"Missing {sorted(required - set(frame))}")
    frame = frame.reset_index(drop=True)
    if (
        frame.empty
        or frame[list(required)].isna().any().any()
        or not frame.id.is_unique
    ):
        raise ValueError("Require one complete row per participant")
    for field in ("endpoint", "predict_day", "outcome_day"):
        if frame[field].nunique() != 1:
            raise ValueError(f"Run separately by {field}")
    days = frame[["predict_day", "outcome_day"]].iloc[0].to_numpy(float)
    if not np.isfinite(days).all() or days[0] >= days[1]:
        raise ValueError("Prediction must precede the outcome")
    cols = sorted(c for c in frame if c.startswith(("module__", "gene__")))
    if not cols or (axis == "within" and frame.study.nunique() != 1):
        raise ValueError(
            "Supply RNA features and exactly one study for within-study CV"
        )
    x, y = frame[cols].to_numpy(float), frame.target.to_numpy(float)
    if np.isinf(x).any() or not np.isfinite(y).all():
        raise ValueError("Infinite RNA feature or missing/nonfinite target")
    if axis == "within":
        partitions = (
            (rep, str(i + 1), train, test)
            for rep in range(repeats)
            for i, (train, test) in enumerate(
                KFold(folds, shuffle=True, random_state=seed + rep).split(x)
            )
        )
    else:
        if frame[key].nunique() < 2:
            raise ValueError(f"At least two {key} groups are required")
        partitions = (
            (0, group, train, test) for group, train, test in splits(frame, axis)
        )
    outputs, metrics, selected = [], [], []
    with threadpool_limits(limits=1):
        for rep, fold, train, test in partitions:
            obs = y[train]
            if len(train) < 4 or np.ptp(obs) == 0:
                raise ValueError(
                    f"{fold}: need at least four training outcomes with variation"
                )
            prep = make_pipeline(
                SimpleImputer(strategy="median", keep_empty_features=True),
                VarianceThreshold(),
                StandardScaler(),
            )
            train_x = prep.fit_transform(x[train])
            test_x = prep.transform(x[test])
            selector = SelectKBest(f_regression, k=min(k, train_x.shape[1])).fit(
                train_x, obs
            )
            xt, xv = selector.transform(train_x), selector.transform(test_x)
            ridge = Ridge(alpha=50).fit(xt, obs).predict(xv)
            extra = ExtraTreesRegressor(
                n_estimators=32, min_samples_leaf=5, random_state=seed + rep, n_jobs=1
            )
            forest = RandomForestRegressor(
                n_estimators=100, min_samples_leaf=5, random_state=seed + rep, n_jobs=1
            )
            predictions = {
                "mean": np.full(len(test), obs.mean()),
                "ridge_all": Ridge(alpha=50).fit(train_x, obs).predict(test_x),
                "forest": forest.fit(xt, obs).predict(xv),
                "ridge_top": ridge,
                "vaxscope_rna": (ridge + extra.fit(xt, obs).predict(xv)) / 2,
            }
            kept = np.asarray(cols)[prep[1].get_support()][selector.get_support()]
            selected.extend((rep, fold, col) for col in kept)
            outputs.append(
                pd.DataFrame(
                    {
                        "repeat": rep,
                        "fold": fold,
                        "id": frame.id.iloc[test].values,
                        "target": y[test],
                        **predictions,
                    }
                )
            )
            for model, predicted in predictions.items():
                metrics.append(
                    (
                        rep,
                        fold,
                        model,
                        len(test),
                        mean_absolute_error(y[test], predicted),
                        np.sqrt(mean_squared_error(y[test], predicted)),
                    )
                )
    return (
        pd.concat(outputs, ignore_index=True),
        pd.DataFrame(metrics, columns="repeat fold model n mae rmse".split()),
        pd.DataFrame(selected, columns="repeat fold feature".split()),
    )


def ranking_auc(pred, model):
    """AUC for ranking high versus low titres from a continuous prediction.

    The positive class is a titre strictly above the comparison median. Ties
    at the median are omitted. Predictions are averaged across repeats for
    each participant. Chance ranking has AUC 0.5.
    """
    rows = []
    for _, part in pred.groupby(["id"], sort=False):
        rows.append((part.target.iloc[0], part[model].mean()))
    y = np.asarray([row[0] for row in rows], float)
    score = np.asarray([row[1] for row in rows], float)
    median = np.median(y)
    keep = y != median
    labels = y[keep] > median
    if keep.sum() < 4 or np.unique(labels).size < 2 or np.unique(score[keep]).size < 2:
        return np.nan
    return float(roc_auc_score(labels.astype(int), score[keep]))


def run(frame, args):
    pred, metrics, selected = evaluate(
        frame, args.axis, args.folds, args.repeats, args.k, args.seed
    )
    pred.to_csv(args.out / "predictions.csv", index=False)
    metrics.to_csv(args.out / "by_fold.csv", index=False)
    selected.to_csv(args.out / "selected.csv", index=False)
    summary = metrics.groupby("model")[["mae", "rmse"]].mean()
    summary["ranking_auc"] = [ranking_auc(pred, model) for model in summary.index]
    summary.to_csv(args.out / "benchmark.csv")
    (args.out / "run.json").write_text(
        json.dumps({"version": __version__, **vars(args)}, default=str, indent=2)
    )
    return summary
