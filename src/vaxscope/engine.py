"""Unified RNA-only & optional-compat modeling, multi-algorithm selection & n=1 inference."""

from __future__ import annotations

import json
import pickle
import warnings
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import spearmanr
from sklearn.base import clone
from sklearn.discriminant_analysis import LinearDiscriminantAnalysis
from sklearn.ensemble import (
    ExtraTreesClassifier,
    ExtraTreesRegressor,
    HistGradientBoostingClassifier,
    HistGradientBoostingRegressor,
    RandomForestClassifier,
    RandomForestRegressor,
)
from sklearn.exceptions import ConvergenceWarning
from sklearn.feature_selection import SelectKBest, VarianceThreshold, f_classif, f_regression
from sklearn.impute import SimpleImputer
from sklearn.linear_model import ElasticNet, LogisticRegression, Ridge
from sklearn.metrics import (
    average_precision_score,
    brier_score_loss,
    mean_absolute_error,
    mean_squared_error,
    roc_auc_score,
)
from sklearn.model_selection import KFold, StratifiedKFold
from sklearn.naive_bayes import GaussianNB
from sklearn.neural_network import MLPClassifier, MLPRegressor
from sklearn.pipeline import make_pipeline
from sklearn.preprocessing import StandardScaler
from sklearn.svm import SVR
from threadpoolctl import threadpool_limits

from . import __version__
from .core import AXES, splits


_DEFAULT_FEATURE_PREFIXES = ("module__", "sclust__", "mclust__", "gene__")
_NON_GENE_COLUMNS = {
    "id",
    "study",
    "target",
    "assay",
    "tissue",
    "endpoint",
    "label_source",
    "predict_day",
    "outcome_day",
    "assay_platform",
    "vaccine_platform",
    "virus",
    "visit",
    "timepoint",
    "anchor",
    "response",
}


def make_response_labels(
    pre_titre: pd.Series,
    post_titre: pd.Series,
    high_fold: float = 4.0,
    low_fold: float = 2.0,
    already_log2: bool = False,
    floor: float | None = None,
    min_per_class: int = 5,
) -> tuple[pd.Series, dict]:
    """Build 3-tier fold-change response labels (High >=4x, Low <2x, exclude 2-4x).

    Returns
    -------
    labels : pd.Series (float: 1.0 High, 0.0 Low, NaN excluded/missing)
    summary : dict with counts and evaluability flag/reason
    """
    pre = pd.to_numeric(pre_titre, errors="coerce")
    post = pd.to_numeric(post_titre, errors="coerce")
    if floor is not None and not already_log2:
        pre = pre.clip(lower=floor)
        post = post.clip(lower=floor)
    valid = np.isfinite(pre) & np.isfinite(post)
    if already_log2:
        log2_fc = post - pre
        hi_thr, lo_thr = np.log2(high_fold), np.log2(low_fold)
    else:
        valid &= (pre > 0) & (post > 0)
        log2_fc = np.log2(post / pre.where(pre > 0))
        hi_thr, lo_thr = np.log2(high_fold), np.log2(low_fold)

    labels = pd.Series(np.nan, index=pre.index, dtype=float)
    labels[valid & (log2_fc >= hi_thr)] = 1.0
    labels[valid & (log2_fc < lo_thr)] = 0.0
    n_high = int((labels == 1.0).sum())
    n_low = int((labels == 0.0).sum())
    n_mid = int((valid & (log2_fc >= lo_thr) & (log2_fc < hi_thr)).sum())
    n_total = int(valid.sum())
    evaluable = (n_high >= min_per_class) and (n_low >= min_per_class)
    if n_total == 0:
        reason = "missing_baseline_or_followup"
    elif n_high < min_per_class and n_low < min_per_class:
        reason = "both_classes_insufficient"
    elif n_low < min_per_class:
        reason = "low_responders_insufficient"
    elif n_high < min_per_class:
        reason = "high_responders_insufficient"
    else:
        reason = "evaluable"
    return labels, {
        "n_valid": n_total,
        "n_high": n_high,
        "n_low": n_low,
        "n_excluded_mid": n_mid,
        "evaluable": evaluable,
        "reason": reason,
    }


def learner_pool(task: str, seed: int = 42) -> dict:
    """7-family learner bank for classification or regression."""
    trees = dict(n_estimators=80, min_samples_leaf=3, random_state=seed, n_jobs=1)
    if task == "classification":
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
                l2_regularization=1.0,
                early_stopping=False,
                random_state=seed,
            ),
            "mlp": MLPClassifier(
                hidden_layer_sizes=(32, 12),
                alpha=1.0,
                activation="tanh",
                solver="lbfgs",
                max_iter=1000,
                random_state=seed,
            ),
        }
    return {
        "ridge": Ridge(alpha=50.0),
        "enet": ElasticNet(alpha=0.05, l1_ratio=0.5, max_iter=5000),
        "svr": SVR(C=2.0),
        "rf": RandomForestRegressor(**trees),
        "extra": ExtraTreesRegressor(**trees),
        "boost": HistGradientBoostingRegressor(
            max_iter=60,
            max_leaf_nodes=7,
            min_samples_leaf=6,
            l2_regularization=1.0,
            early_stopping=False,
            random_state=seed,
        ),
        "mlp": MLPRegressor(
            hidden_layer_sizes=(32, 12),
            alpha=1.0,
            activation="tanh",
            solver="lbfgs",
            max_iter=1000,
            random_state=seed,
        ),
    }


def _fit_predict_one(model, xtr, ytr, xte, task: str) -> np.ndarray:
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", ConvergenceWarning)
        warnings.simplefilter("ignore", UserWarning)
        m = clone(model).fit(xtr, ytr)
        if task == "classification":
            probs = m.predict_proba(xte)
            if probs.shape[1] == 2:
                return probs[:, 1]
            # Degenerate single-class safety
            return np.full(len(xte), float(ytr.mean()))
        return m.predict(xte)


def _core_predict(xtr, ytr, xte, task: str, seed: int = 42) -> np.ndarray:
    """Track 1 VaxScope Core ensemble (50/50 linear + 32 ExtraTrees)."""
    if task == "classification":
        p1 = _fit_predict_one(LogisticRegression(C=0.5, max_iter=2000), xtr, ytr, xte, task)
        p2 = _fit_predict_one(
            ExtraTreesClassifier(n_estimators=32, min_samples_leaf=5, random_state=seed, n_jobs=1),
            xtr, ytr, xte, task,
        )
        return 0.5 * (p1 + p2)
    p1 = _fit_predict_one(Ridge(alpha=50.0), xtr, ytr, xte, task)
    p2 = _fit_predict_one(
        ExtraTreesRegressor(n_estimators=32, min_samples_leaf=5, random_state=seed, n_jobs=1),
        xtr, ytr, xte, task,
    )
    return 0.5 * (p1 + p2)


def _make_prep():
    """Return the leakage-guarded preprocessing pipeline used on raw feature matrices."""
    return make_pipeline(
        SimpleImputer(strategy="median", keep_empty_features=True),
        VarianceThreshold(),
        StandardScaler(),
    )


def _normalize_locked_gene_sets(
    locked_gene_sets: dict[str, list[str]] | None,
    feature_prefixes: tuple[str, ...],
    existing_columns: set[str],
) -> dict[str, list[str]]:
    """Normalize locked gene-set keys so they match VaxScope feature columns."""
    normalized: dict[str, list[str]] = {}
    for key, members in (locked_gene_sets or {}).items():
        members = sorted({str(g) for g in members if str(g)})
        if not members:
            continue
        if key in existing_columns or any(key.startswith(p) for p in feature_prefixes):
            normalized[key] = members
            continue
        prefixed = next(
            (f"{pref}{key}" for pref in feature_prefixes if f"{pref}{key}" in existing_columns),
            None,
        )
        normalized[prefixed or f"{feature_prefixes[0]}{key}"] = members
    return normalized


def _augment_with_locked_gene_sets(
    frame: pd.DataFrame,
    locked_gene_sets: dict[str, list[str]] | None,
    feature_prefixes: tuple[str, ...],
    min_genes: int = 5,
    min_coverage: float = 0.6,
) -> pd.DataFrame:
    """Score locked gene sets from raw gene columns when feature columns are absent.

    Raw gene expression columns are rank-normalized within each sample (0-1
    percentile ranks, matching Tier-1/Tier-2/Tier-3 scoring), and each locked
    gene set is scored as the mean member rank. Existing prefixed feature
    columns are used directly and take precedence over raw-gene scoring.
    """
    if not locked_gene_sets:
        return frame
    missing = {k: v for k, v in locked_gene_sets.items() if k not in frame.columns}
    if not missing:
        return frame
    out = frame.copy()
    prefixed = tuple(feature_prefixes) + ("clinical__", "cell__", "ref__")
    candidate_cols = []
    for c in out.columns:
        if c in _NON_GENE_COLUMNS or c.startswith(prefixed):
            continue
        if pd.to_numeric(out[c], errors="coerce").notna().any():
            candidate_cols.append(c)
    if not candidate_cols:
        return out
    rank_mat = out[candidate_cols].apply(pd.to_numeric, errors="coerce").rank(axis=1, pct=True)
    for feat, members in missing.items():
        keep = [g for g in members if g in rank_mat.columns]
        coverage = len(keep) / max(1, len(members))
        if len(keep) >= min_genes and coverage >= min_coverage:
            out[feat] = rank_mat[keep].mean(axis=1)
    return out


def _inner_split_indices(
    y_fit: np.ndarray,
    task: str,
    seed: int,
    inner_groups: np.ndarray | None,
) -> list[tuple[np.ndarray, np.ndarray]]:
    """Construct inner CV splits on the outer training fold only."""
    n_rows = len(y_fit)
    if inner_groups is not None and len(inner_groups) == n_rows and len(np.unique(inner_groups)) >= 3:
        return [
            (np.where(inner_groups != g)[0], np.where(inner_groups == g)[0])
            for g in np.unique(inner_groups)
        ]
    if task == "classification":
        min_c = int(np.bincount(y_fit.astype(int)).min())
        n_sp = max(2, min(3, min_c, n_rows // 2))
        if min_c >= 2 and n_rows >= n_sp:
            return list(
                StratifiedKFold(n_sp, shuffle=True, random_state=seed).split(
                    np.zeros(n_rows), y_fit.astype(int)
                )
            )
    n_sp = max(2, min(3, n_rows // 2)) if n_rows >= 4 else 2
    n_sp = min(n_sp, n_rows)
    return list(KFold(n_sp, shuffle=True, random_state=seed).split(np.zeros(n_rows)))


def _inner_cv_losses(
    xtr: np.ndarray,
    y_fit: np.ndarray,
    task: str,
    k: int,
    seed: int,
    pool: dict,
    inner_groups: np.ndarray | None,
) -> dict[str, float]:
    """Evaluate each learner inside outer training data with inner-CV-only screening.

    For every inner split we refit median imputation, variance pruning, scaling,
    and SelectKBest on the inner training portion only, then score the inner
    validation portion. This removes inner-loop feature-selection leakage.
    """
    score_fn = f_classif if task == "classification" else f_regression
    inner_splits = _inner_split_indices(y_fit, task, seed, inner_groups)
    inner_losses: dict[str, list[float]] = {name: [] for name in pool}
    for itr, iva in inner_splits:
        if len(itr) == 0 or len(iva) == 0:
            continue
        if task == "classification" and np.unique(y_fit[itr]).size < 2:
            continue
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            prep_in = _make_prep()
            tr_in = prep_in.fit_transform(xtr[itr])
            va_in = prep_in.transform(xtr[iva])
            if tr_in.shape[1] == 0:
                for name in pool:
                    p_in = np.full(len(iva), float(y_fit[itr].mean()))
                    err = (
                        float(np.mean((y_fit[iva] - p_in) ** 2))
                        if task == "classification"
                        else float(np.mean(np.abs(y_fit[iva] - p_in)))
                    )
                    inner_losses[name].append(err)
                continue
            sel_in = SelectKBest(score_fn, k=min(k, tr_in.shape[1])).fit(tr_in, y_fit[itr])
            xin = sel_in.transform(tr_in)
            xv_in = sel_in.transform(va_in)
            for name, est in pool.items():
                p_in = _fit_predict_one(est, xin, y_fit[itr], xv_in, task)
                err = (
                    float(np.mean((y_fit[iva] - p_in) ** 2))
                    if task == "classification"
                    else float(np.mean(np.abs(y_fit[iva] - p_in)))
                )
                inner_losses[name].append(err)
    return {
        name: (float(np.mean(vals)) if vals else np.inf)
        for name, vals in inner_losses.items()
    }


def fit_predict_engines(
    xtr: np.ndarray,
    ytr: np.ndarray,
    xte: np.ndarray,
    task: str = "classification",
    k: int = 10,
    seed: int = 42,
    learners: list[str] | None = None,
    vote_threshold: int = 4,
    anchor_tr: np.ndarray | None = None,
    anchor_te: np.ndarray | None = None,
    inner_groups: np.ndarray | None = None,
) -> tuple[dict[str, np.ndarray], list[int], str, dict[str, float]]:
    """Run training-fold-only preprocessing, top-k F-test, Core, Best & Consensus engines."""
    if task == "regression" and anchor_tr is not None and anchor_te is not None:
        y_fit = ytr - anchor_tr
        offset = anchor_te
    else:
        y_fit = ytr
        offset = np.zeros(len(xte), dtype=float)

    prep = _make_prep()
    tr_x = prep.fit_transform(xtr)
    te_x = prep.transform(xte)
    if tr_x.shape[1] == 0:
        const = np.full(len(xte), float(y_fit.mean())) + offset
        return {"baseline": const, "core": const, "best": const, "consensus": const}, [], "baseline", {}

    score_fn = f_classif if task == "classification" else f_regression
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        sel = SelectKBest(score_fn, k=min(k, tr_x.shape[1])).fit(tr_x, y_fit)
    xt, xv = sel.transform(tr_x), sel.transform(te_x)
    vt_idx = np.where(prep[1].get_support())[0]
    kept_idx = vt_idx[sel.get_support()].tolist()

    pool_all = learner_pool(task, seed=seed)
    pool = {name: pool_all[name] for name in (learners or list(pool_all.keys())) if name in pool_all}

    # Inner CV for Best learner selection (strictly inside training fold; prep/SelectKBest refit per inner split)
    mean_inner = _inner_cv_losses(xtr, y_fit, task, k, seed, pool, inner_groups)
    best_name = min(mean_inner, key=mean_inner.get)

    preds: dict[str, np.ndarray] = {}
    preds["baseline"] = np.full(len(xte), float(y_fit.mean())) + offset
    preds["core"] = _core_predict(xt, y_fit, xv, task, seed=seed) + offset

    member_preds = []
    for name, est in pool.items():
        p = _fit_predict_one(est, xt, y_fit, xv, task) + offset
        preds[name] = p
        member_preds.append(p)

    preds["best"] = preds[best_name]
    stacked = np.vstack(member_preds)
    if task == "classification":
        # Consensus probability = mean across learners; vote_fraction = fraction >= 0.5
        preds["consensus"] = np.clip(stacked.mean(axis=0), 0.0, 1.0)
        preds["consensus_vote"] = ((stacked >= 0.5).sum(axis=0) >= vote_threshold).astype(float)
    else:
        preds["consensus"] = np.median(stacked, axis=0)
        preds["consensus_mean"] = stacked.mean(axis=0)
    return preds, kept_idx, best_name, mean_inner


def compute_metrics(y_true: np.ndarray, y_pred: np.ndarray, task: str) -> dict[str, float]:
    y = np.asarray(y_true, dtype=float)
    p = np.asarray(y_pred, dtype=float)
    if task == "classification":
        p = np.clip(p, 0.0, 1.0)
        both = np.unique(y).size == 2
        return {
            "auroc": float(roc_auc_score(y, p)) if both else np.nan,
            "auprc": float(average_precision_score(y, p)) if both else np.nan,
            "brier": float(brier_score_loss(y, p)),
            "ece": float(expected_calibration_error(y, p)),
        }
    rho = float(spearmanr(y, p).statistic) if np.unique(p).size > 1 and np.unique(y).size > 1 else np.nan
    return {
        "mae": float(mean_absolute_error(y, p)),
        "rmse": float(np.sqrt(mean_squared_error(y, p))),
        "rho": rho,
    }


def expected_calibration_error(y_true: np.ndarray, y_prob: np.ndarray, n_bins: int = 5) -> float:
    bins = np.linspace(0.0, 1.0, n_bins + 1)
    ece = 0.0
    n = len(y_true)
    for lo, hi in zip(bins[:-1], bins[1:]):
        mask = (y_prob >= lo) & (y_prob <= hi if hi == 1.0 else y_prob < hi)
        if mask.any():
            ece += (mask.sum() / n) * abs(y_true[mask].mean() - y_prob[mask].mean())
    return float(ece)


def fit_bundle(
    frame: pd.DataFrame,
    task: str = "classification",
    k: int = 10,
    seed: int = 42,
    mode: str = "core",
    anchor_col: str | None = None,
    use_clinical: bool = False,
    feature_prefixes: tuple[str, ...] = ("module__", "sclust__", "mclust__", "gene__"),
    locked_gene_sets: dict[str, list[str]] | None = None,
    inner_groups: np.ndarray | None = None,
    locked_gene_set_min_genes: int = 5,
    locked_gene_set_min_coverage: float = 0.6,
) -> dict:
    """Fit a locked portable VaxScope model bundle for cohort or single-subject (n=1) inference."""
    locked_norm = _normalize_locked_gene_sets(
        locked_gene_sets, feature_prefixes, set(frame.columns)
    )
    if locked_norm:
        frame = _augment_with_locked_gene_sets(
            frame,
            locked_norm,
            feature_prefixes,
            min_genes=locked_gene_set_min_genes,
            min_coverage=locked_gene_set_min_coverage,
        )
    rna_cols = sorted(c for c in frame.columns if c.startswith(feature_prefixes))
    clin_cols = sorted(c for c in frame.columns if c.startswith("clinical__")) if use_clinical else []
    cols = clin_cols + rna_cols
    if not cols:
        raise ValueError("No eligible feature columns found for fitting")
    x = frame[cols].to_numpy(float)
    y = frame["target"].to_numpy(float)
    anchor_tr = frame[anchor_col].to_numpy(float) if (anchor_col and task == "regression") else None
    y_fit = (y - anchor_tr) if anchor_tr is not None else y

    prep = _make_prep()
    tr_x = prep.fit_transform(x)
    score_fn = f_classif if task == "classification" else f_regression
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        sel = SelectKBest(score_fn, k=min(k, tr_x.shape[1])).fit(tr_x, y_fit)
    xt = sel.transform(tr_x)
    vt_idx = np.where(prep[1].get_support())[0]
    selected_features = [cols[i] for i in vt_idx[sel.get_support()]]

    pool = learner_pool(task, seed=seed)
    fitted = {}
    best_name: str | None = None
    mean_inner: dict[str, float] = {}
    with threadpool_limits(limits=1):
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            if task == "classification":
                fitted["core_lin"] = LogisticRegression(C=0.5, max_iter=2000).fit(xt, y_fit)
                fitted["core_et"] = ExtraTreesClassifier(
                    n_estimators=32, min_samples_leaf=5, random_state=seed, n_jobs=1
                ).fit(xt, y_fit)
            else:
                fitted["core_lin"] = Ridge(alpha=50.0).fit(xt, y_fit)
                fitted["core_et"] = ExtraTreesRegressor(
                    n_estimators=32, min_samples_leaf=5, random_state=seed, n_jobs=1
                ).fit(xt, y_fit)
            if mode in ("best", "consensus", "all"):
                mean_inner = _inner_cv_losses(x, y_fit, task, k, seed, pool, inner_groups)
                best_name = min(mean_inner, key=mean_inner.get)
                for name, est in pool.items():
                    fitted[name] = clone(est).fit(xt, y_fit)

    return {
        "version": __version__,
        "task": task,
        "mode": mode,
        "anchor_col": anchor_col,
        "use_clinical": use_clinical,
        "input_columns": cols,
        "selected_features": selected_features,
        "prep": prep,
        "selector": sel,
        "models": fitted,
        "best_name": best_name,
        "inner_cv_loss": mean_inner,
        "feature_prefixes": list(feature_prefixes),
        "locked_gene_sets": locked_norm,
        "locked_gene_set_min_genes": int(locked_gene_set_min_genes),
        "locked_gene_set_min_coverage": float(locked_gene_set_min_coverage),
        "train_n": int(len(frame)),
        "train_target_mean": float(y.mean()),
    }


def predict_bundle(bundle: dict, frame: pd.DataFrame) -> pd.DataFrame:
    """Score either a single subject (n=1) or a cohort using a locked VaxScope bundle."""
    feature_prefixes = tuple(
        bundle.get(
            "feature_prefixes",
            ["module__", "sclust__", "mclust__", "gene__"],
        )
    )
    frame_work = _augment_with_locked_gene_sets(
        frame,
        bundle.get("locked_gene_sets") or {},
        feature_prefixes,
        min_genes=int(bundle.get("locked_gene_set_min_genes", 5)),
        min_coverage=float(bundle.get("locked_gene_set_min_coverage", 0.6)),
    )
    cols = bundle["input_columns"]
    x_df = pd.DataFrame(index=frame_work.index)
    for c in cols:
        x_df[c] = pd.to_numeric(frame_work[c], errors="coerce") if c in frame_work.columns else np.nan
    x = x_df.to_numpy(float)
    xt = bundle["selector"].transform(bundle["prep"].transform(x))
    task = bundle["task"]
    anchor_col = bundle.get("anchor_col")
    offset = (
        frame_work[anchor_col].to_numpy(float)
        if (anchor_col and task == "regression" and anchor_col in frame_work.columns)
        else np.zeros(len(frame_work))
    )

    def _p(m):
        return m.predict_proba(xt)[:, 1] if task == "classification" else m.predict(xt)

    models = bundle["models"]
    core_p = 0.5 * (_p(models["core_lin"]) + _p(models["core_et"])) + offset
    out = pd.DataFrame(
        {
            "id": frame_work["id"].astype(str).values
            if "id" in frame_work.columns
            else np.arange(len(frame_work)).astype(str),
            "core": core_p,
        }
    )
    pool_keys = [k for k in models if k not in ("core_lin", "core_et")]
    if pool_keys:
        stacked = np.vstack([_p(models[k]) + offset for k in pool_keys])
        for idx, k in enumerate(pool_keys):
            out[k] = stacked[idx]
        if task == "classification":
            out["consensus"] = np.clip(stacked.mean(axis=0), 0.0, 1.0)
            out["consensus_votes_high"] = (stacked >= 0.5).sum(axis=0)
            out["predicted_class"] = np.where(out["consensus"] >= 0.5, "High", "Low")
        else:
            out["consensus"] = np.median(stacked, axis=0)
    elif task == "classification":
        out["predicted_class"] = np.where(out["core"] >= 0.5, "High", "Low")
    best_name = bundle.get("best_name")
    if best_name and best_name in models:
        out["best"] = _p(models[best_name]) + offset
    return out


def save_bundle(bundle: dict, path: Path):
    path.parent.mkdir(parents=True, exist_ok=True)
    with open(path, "wb") as fh:
        pickle.dump(bundle, fh)
    meta = {
        k: v
        for k, v in bundle.items()
        if k not in ("prep", "selector", "models", "locked_gene_sets", "inner_cv_loss")
    }
    meta["inner_cv_loss"] = {
        str(k): (float(v) if np.isfinite(v) else None)
        for k, v in (bundle.get("inner_cv_loss") or {}).items()
    }
    meta["n_locked_gene_sets"] = len(bundle.get("locked_gene_sets", {}))
    meta["locked_gene_set_keys"] = sorted(bundle.get("locked_gene_sets", {}))
    path.with_suffix(".json").write_text(json.dumps(meta, indent=2))


def load_bundle(path: Path) -> dict:
    with open(path, "rb") as fh:
        return pickle.load(fh)


def load_gene_sets_file(path: Path) -> dict[str, list[str]]:
    """Load locked gene sets from JSON (feature -> list) or CSV (feature,genes)."""
    path = Path(path)
    if path.suffix.lower() == ".json":
        payload = json.loads(path.read_text())
        if not isinstance(payload, dict):
            raise ValueError("Gene-set JSON must map feature names to lists of genes")
        return {str(k): [str(g) for g in v] for k, v in payload.items()}
    df = pd.read_csv(path)
    if not {"feature", "genes"} <= set(df.columns):
        raise ValueError("Gene-set CSV requires columns: feature,genes (genes separated by ';')")
    return {
        str(r.feature): [g.strip() for g in str(r.genes).split(";") if g.strip()]
        for r in df.itertuples(index=False)
    }


def register(commands):
    p_fit = commands.add_parser("fit", help="Fit and save a locked VaxScope model bundle")
    p_fit.add_argument("csv")
    p_fit.add_argument("--out", required=True, type=Path)
    p_fit.add_argument("--task", choices=["classification", "regression"], default="classification")
    p_fit.add_argument("--mode", choices=["core", "best", "consensus", "all"], default="all")
    p_fit.add_argument("--k", type=int, default=10)
    p_fit.add_argument("--seed", type=int, default=42)
    p_fit.add_argument("--anchor", default=None)
    p_fit.add_argument("--use-clinical", action="store_true")
    p_fit.add_argument(
        "--gene-sets",
        type=Path,
        default=None,
        help="Optional JSON/CSV locked gene-set mapping (feature -> member genes) for raw-gene scoring",
    )

    p_pred = commands.add_parser("predict", help="Predict single subject (n=1) or cohort from locked bundle")
    p_pred.add_argument("csv")
    p_pred.add_argument("--model", required=True, type=Path)
    p_pred.add_argument("--out", required=True, type=Path)


def run_cli(args, read_fn):
    if args.cmd == "fit":
        df = read_fn(args.csv)
        locked = load_gene_sets_file(args.gene_sets) if getattr(args, "gene_sets", None) else None
        bundle = fit_bundle(
            df,
            task=args.task,
            k=args.k,
            seed=args.seed,
            mode=args.mode,
            anchor_col=args.anchor,
            use_clinical=args.use_clinical,
            locked_gene_sets=locked,
            inner_groups=df["study"].astype(str).to_numpy() if "study" in df.columns else None,
        )
        save_bundle(bundle, args.out / "vaxscope_model.pkl")
        print(
            f"Saved locked {args.task} bundle ({len(bundle['selected_features'])} features, "
            f"n={bundle['train_n']}) -> {args.out / 'vaxscope_model.pkl'}"
        )
    elif args.cmd == "predict":
        df = read_fn(args.csv)
        bundle = load_bundle(args.model)
        preds = predict_bundle(bundle, df)
        preds.to_csv(args.out / "predictions.csv", index=False)
        print(preds.head(10).to_string(index=False))
