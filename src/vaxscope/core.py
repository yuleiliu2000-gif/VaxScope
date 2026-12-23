"""Predeclared model configurations, with all fitting confined to training studies."""

from pathlib import Path
import json, warnings
import numpy as np
import pandas as pd
from sklearn import metrics as m
from sklearn.base import clone
from sklearn.pipeline import make_pipeline
from sklearn.preprocessing import StandardScaler
from sklearn.compose import ColumnTransformer
from sklearn.decomposition import PCA
from sklearn.impute import SimpleImputer
from sklearn.feature_selection import SelectKBest, f_classif, f_regression
from sklearn.linear_model import LogisticRegression, Ridge, ElasticNet
from sklearn.ensemble import (
    RandomForestClassifier,
    ExtraTreesClassifier,
    HistGradientBoostingClassifier,
)
from sklearn.neural_network import MLPClassifier
from sklearn.discriminant_analysis import LinearDiscriminantAnalysis
from sklearn.naive_bayes import GaussianNB
from sklearn.feature_selection import VarianceThreshold
from threadpoolctl import threadpool_limits
import sklearn
from . import __version__

AXES = ("study", "assay_platform", "vaccine_platform", "virus")


def models(task, seed):
    if task == "regression":
        return {
            "ridge": Ridge(alpha=10),
            "enet": ElasticNet(alpha=0.05, l1_ratio=0.5, max_iter=5000),
        }
    trees = dict(n_estimators=80, min_samples_leaf=3, random_state=seed, n_jobs=1)
    return {
        "logit": LogisticRegression(C=0.5, max_iter=2000),
        "lda": LinearDiscriminantAnalysis(solver="lsqr", shrinkage="auto"),
        "nb": GaussianNB(),
        "rf": RandomForestClassifier(**trees),
        "extra": ExtraTreesClassifier(**trees),
        "boost": HistGradientBoostingClassifier(
            max_iter=60,
            max_leaf_nodes=7,
            min_samples_leaf=6,
            l2_regularization=1,
            early_stopping=False,
            random_state=seed,
        ),
        "mlp": MLPClassifier(
            hidden_layer_sizes=(32, 12),
            alpha=1.0,
            activation="tanh",
            solver="lbfgs",
            max_iter=1500,
            random_state=seed,
        ),
    }


def splits(frame, axis):
    # Exclude all studies that overlap a held-out domain, even if a study spans domains.
    for value in sorted(frame[axis].unique()):
        test = frame.index[frame[axis] == value]
        train = frame.index[~frame.study.isin(frame.loc[test, "study"])]
        yield str(value), train, test


def pipeline(cols, block, model, task, k):
    def norm():
        return [
            SimpleImputer(strategy="median", keep_empty_features=True),
            StandardScaler(),
        ]

    tr = [("clinical", make_pipeline(*norm()), cols["clinical"])]
    for key in block.split("+"):
        if key == "clinical":
            continue
        names = cols["gene" if key == "pca" else key]
        steps = norm()
        if key == "pca":
            steps.append(VarianceThreshold())
            steps.append(PCA(n_components=0.85, svd_solver="full"))
        elif key not in ("ref", "panel", "cell"):
            steps.append(
                SelectKBest(
                    f_classif if task == "classification" else f_regression,
                    k=min(len(names), k),
                )
            )
        tr.append((key, make_pipeline(*steps), names))
    return make_pipeline(ColumnTransformer(tr), clone(model))


def scores(y, p, cls):
    if not cls:
        return {
            "mae": m.mean_absolute_error(y, p),
            "rmse": np.sqrt(m.mean_squared_error(y, p)),
        }
    both = np.unique(y).size == 2
    return dict(
        auroc=m.roc_auc_score(y, p) if both else np.nan,
        ap=m.average_precision_score(y, p) if both else np.nan,
        brier=m.brier_score_loss(y, p),
        balanced_accuracy=m.balanced_accuracy_score(y, p >= 0.5) if both else np.nan,
        f1=m.f1_score(y, p >= 0.5, zero_division=0) if both else np.nan,
    )


def predict(pipe, x, cls):
    return pipe.predict_proba(x)[:, 1] if cls else pipe.predict(x)


def check(d, axis, cls):
    required = {
        "id",
        "study",
        axis,
        "target",
        "endpoint",
        "label_source",
        "predict_day",
        "outcome_day",
        "assay",
        "tissue",
    }
    if required - set(d):
        raise ValueError(f"Missing {sorted(required-set(d))}")
    if not len(d) or d[list(required)].isna().any().any() or d.id.duplicated().any():
        raise ValueError("One complete unique row per participant required")
    for key in required - {"study", "id", axis, "target"}:
        if d[key].nunique() != 1:
            raise ValueError(f"Split input by {key} before running")
    if d.label_source.iloc[0] not in ("measured", "synthetic"):
        raise ValueError("Only measured outcomes or marked synthetic demos")
    if not (float(d.predict_day.iloc[0]) < float(d.outcome_day.iloc[0])):
        raise ValueError("Prediction must precede outcome")
    if not np.isfinite(d.target.to_numpy(float)).all() or (
        cls and set(d.target) != {0, 1}
    ):
        raise ValueError(
            "Require finite numeric targets, both 0 and 1 for classification"
        )
    if d[axis].nunique() < 2:
        raise ValueError(f"Need multiple {axis} groups")
    for val, train, test in splits(d, axis):
        if d.loc[train, "study"].nunique() < 2:
            raise ValueError(
                f"{val}: need at least two other independent training studies"
            )
        for _, fit, valid in splits(d.loc[train], "study"):
            if (
                len(fit) < 4
                or d.loc[fit, "target"].nunique() < 2
                or (cls and d.loc[fit, "target"].value_counts().min() < 2)
            ):
                raise ValueError(
                    f"{val}: inadequate outcome variation in inner training set"
                )


def run(*args, **kwargs):
    with threadpool_limits(limits=1):
        return _run(*args, **kwargs)


def _run(d, out, axis="study", task="classification", learners="all", k=10, seed=42):
    d = d.reset_index(drop=True).copy()
    cls = task == "classification"
    if axis not in AXES or task not in ("classification", "regression") or k < 1:
        raise ValueError("Invalid split, task or k")
    check(d, axis, cls)
    cols = {
        b: [n for n in d if n.startswith(b + "__")]
        for b in ("clinical", "module", "gene", "cell", "ref", "panel")
    }
    if not cols["clinical"]:
        raise ValueError("Missing clinical__ columns")
    if len(cols["ref"]) > 1:
        raise ValueError("ref__ must contain one reference score")
    if cols["panel"] and len(cols["panel"]) != 12:
        raise ValueError("panel__ requires 12 prespecified module scores")
    families = [b for b in ["module", "gene", "cell"] if cols[b]]
    if cols["gene"]:
        families.append("pca")
    if not families:
        raise ValueError("Missing RNA features")
    blocks = ["clinical"] + [b for b in ["ref", "panel"] if cols[b]] + families
    if len(families) > 1:
        blocks.append("+".join(families))
    bank = models(task, seed)
    if learners != "all":
        keys = learners.split(",")
        if not set(keys) <= set(bank):
            raise ValueError("Available: " + ",".join(bank))
        bank = {n: bank[n] for n in keys}
    x = d[sum(cols.values(), [])].astype(float)
    if np.isinf(x.values).any():
        raise ValueError("Infinite features")
    y = d.target.astype(float)
    rows = []
    sel = []
    configs = []
    issues = []
    loss = "brier" if cls else "mae"

    def fit_model(block, name, tr):
        pipe = pipeline(cols, block, bank[name], task, k)
        with warnings.catch_warnings(record=True) as events:
            warnings.simplefilter("always")
            pipe.fit(x.loc[tr], y.loc[tr])
        for w in events:
            issues.append((block, name, w.category.__name__, str(w.message)))
        return pipe

    for val, tr, te in splits(d, axis):
        choices = {}
        for block in blocks:
            for name in bank:
                errors = []
                for _, ft, va in splits(d.loc[tr], "study"):
                    pipe = fit_model(block, name, ft)
                    errors.append(
                        scores(y.loc[va], predict(pipe, x.loc[va], cls), cls)[loss]
                    )
                error = np.mean(errors)
                if not np.isfinite(error):
                    raise ValueError("Nonfinite inner loss")
                pipe = fit_model(block, name, tr)
                pred = predict(pipe, x.loc[te], cls)
                choices[(block, name)] = (error, pred)
                if "module" in block.split("+"):
                    selected = pipe[0].named_transformers_["module"][-1].get_support()
                    for mod in np.array(cols["module"])[selected]:
                        sel.append((val, block, name, mod.split("__", 1)[1]))
        winners = {}
        for b in blocks + ["selected_RNA"]:
            pool = [
                key
                for key in choices
                if (
                    key[0] == b
                    if b != "selected_RNA"
                    else key[0] in families or "+" in key[0]
                )
            ]
            win = min(pool, key=lambda key: choices[key][0])
            winners[b] = win
            configs.append((val, b, *win, choices[win][0], len(tr), len(te)))
        for (b, n), (err, pred) in choices.items():
            names = [b + "|" + n] + [
                label for label, key in winners.items() if key == (b, n)
            ]
            for label in names:
                for i, p in zip(te, pred):
                    rows.append((val, d.study[i], d.id[i], label, b, n, err, y[i], p))
    o = Path(out)
    o.mkdir(parents=True, exist_ok=True)
    predictions = pd.DataFrame(
        rows,
        columns="held_out study id model block learner inner_loss target prediction".split(),
    )
    predictions.to_csv(o / "predictions.csv", index=False)
    pd.DataFrame(
        configs,
        columns="held_out model block learner inner_loss n_train n_test".split(),
    ).to_csv(o / "choices.csv", index=False)
    selections = pd.DataFrame(sel, columns="held_out block learner module".split())
    selections.to_csv(o / "module_selection.csv", index=False)
    freq = (
        selections.drop_duplicates(["held_out", "block", "module"])
        .groupby(["block", "module"])
        .size()
        .rename("selected_folds")
        .reset_index()
    )
    freq["total_folds"] = d[axis].nunique()
    freq["frequency"] = freq.selected_folds / freq.total_folds
    freq.to_csv(o / "module_frequency.csv", index=False)
    results = []
    for (v, label), part in predictions.groupby(["held_out", "model"]):
        results.append(
            dict(
                held_out=v,
                model=label,
                n=len(part),
                observed_mean=part.target.mean(),
                **scores(part.target, part.prediction, cls),
            )
        )
    res = pd.DataFrame(results)
    base = res[res.model == "clinical"].set_index("held_out")[loss]
    res["gain"] = res.held_out.map(base) - res[loss]
    res.to_csv(o / "by_group.csv", index=False)
    summary = res.groupby("model")[
        list(scores(y, np.zeros(len(y)), cls)) + ["gain"]
    ].mean()
    summary["groups"] = res.groupby("model").size()
    if cls:
        summary["two_class_groups"] = res.groupby("model").auroc.count()
    summary.to_csv(o / "benchmark.csv")
    pd.DataFrame(
        issues, columns=["block", "learner", "category", "message"]
    ).value_counts().rename("count").to_csv(o / "warnings.csv")
    config = dict(
        version=__version__,
        sklearn=sklearn.__version__,
        axis=axis,
        seed=seed,
        k=k,
        task=task,
        learners=list(bank),
        primary_loss=loss,
        features=cols,
        **{
            key: str(d[key].iloc[0])
            for key in [
                "label_source",
                "predict_day",
                "outcome_day",
                "endpoint",
                "assay",
                "tissue",
            ]
        },
    )
    (o / "run.json").write_text(json.dumps(config, indent=2, ensure_ascii=False))
    return summary
