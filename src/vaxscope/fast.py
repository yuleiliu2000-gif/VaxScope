"""Fixed, study-held-out recipes for rapid comparisons; no inner model search."""
from time import perf_counter
from pathlib import Path
import json
import numpy as np
import pandas as pd
import sklearn
from sklearn.linear_model import Ridge, LogisticRegression
from sklearn.ensemble import ExtraTreesClassifier, ExtraTreesRegressor
from threadpoolctl import threadpool_limits
from . import __version__
from .core import AXES, check, scores, splits, pipeline, predict


def fixed_predictions(x, y, z, cls, n_clinical, seed=42, trees=True):
    """Fit each view separately. Input scaling and selection must be training-only."""
    preds = {}
    train_seconds = predict_seconds = 0.0
    for view, size in [('clinical', n_clinical), ('joint', x.shape[1])]:
        bank = {'linear': LogisticRegression(C=.02, max_iter=2000) if cls else Ridge(alpha=50.)}
        if trees:
            bank['extra'] = (ExtraTreesClassifier if cls else ExtraTreesRegressor)(
                n_estimators=32, min_samples_leaf=5, random_state=seed, n_jobs=1)
        for name, model in bank.items():
            t = perf_counter()
            model.fit(x[:, :size], y)
            middle = perf_counter()
            preds[view + '_' + name] = predict(model, z[:, :size], cls)
            train_seconds += middle - t
            predict_seconds += perf_counter() - middle
        preds[view] = np.mean([preds[view + '_' + n] for n in bank], axis=0)
    preds['blend'] = (preds['clinical'] + preds['joint']) / 2
    return preds, train_seconds, predict_seconds


def evaluate(d, out, axis='study', task='classification', k=10, seed=42, trees=True, anchor=None):
    if axis not in AXES or task not in ('classification', 'regression') or k < 1:
        raise ValueError('Invalid task, k or split')
    d = d.reset_index(drop=True)
    cls = task == 'classification'
    if anchor is not None:
        if cls:
            raise ValueError('anchor is only supported for regression')
        if anchor not in d.columns:
            raise ValueError(f'Anchor column not found: {anchor}')
        base = d[anchor].astype(float).to_numpy()
        if not np.isfinite(base).all():
            raise ValueError('Anchor column contains non-finite values')
    else:
        base = None
    check(d, axis, cls)
    cols = {key: [c for c in d if c.startswith(key + '__')] for key in ('clinical', 'module')}
    if not all(cols.values()):
        raise ValueError('Require both clinical__ and module__ columns')
    x = d[cols['clinical'] + cols['module']].astype(float)
    if np.isinf(x.values).any():
        raise ValueError('Infinite features')
    y = d.target.to_numpy(float)
    results, metrics, selections = [], [], []
    with threadpool_limits(limits=1):
        for group, tr, te in splits(d, axis):
            t = perf_counter()
            y_fit = y[tr] - base[tr] if base is not None else y[tr]
            pre = pipeline(cols, 'module', Ridge(), task, k)[0]
            xx = pre.fit_transform(x.loc[tr], y_fit)
            zz = pre.transform(x.loc[te])
            prep = perf_counter() - t
            p, fit, infer = fixed_predictions(xx, y_fit, zz, cls, len(cols['clinical']), seed, trees)
            if base is not None:
                p = {name: vals + base[te] for name, vals in p.items()}
            results.append(pd.DataFrame(dict(id=d.loc[te, 'id'].values, held_out=group,
                                             target=y[te], **p)))
            for name in ('clinical', 'joint', 'blend'):
                metrics.append(dict(held_out=group, model=name, n=len(te), **scores(y[te], p[name], cls)))
            mask = pre.named_transformers_['module'][-1].get_support()
            selections.append(dict(held_out=group, prep_s=prep, fit_s=fit, predict_s=infer,
                                   modules='|'.join(np.array(cols['module'])[mask])))
    out = Path(out)
    out.mkdir(parents=True, exist_ok=True)
    pd.concat(results).to_csv(out / 'predictions.csv', index=False)
    pd.DataFrame(selections).to_csv(out / 'timing_and_modules.csv', index=False)
    m = pd.DataFrame(metrics)
    m.to_csv(out / 'by_group.csv', index=False)
    summary = m.drop(columns=['held_out', 'n']).groupby('model').mean()
    summary.to_csv(out / 'benchmark.csv')
    (out / 'run.json').write_text(json.dumps({
        'version': __version__,
        'mode': 'fast',
        'sklearn': sklearn.__version__,
        'axis': axis,
        'task': task,
        'k': k,
        'seed': seed,
        'trees': trees,
        'anchor': anchor,
        'n_samples': len(d),
        'n_clinical': len(cols['clinical']),
        'n_modules': len(cols['module']),
    }, indent=2))
    return summary
