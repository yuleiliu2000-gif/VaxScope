"""Participant-level RNA scores and independent evidence-set enrichment."""

import numpy as np
import pandas as pd
from scipy.stats import hypergeom, false_discovery_control


def membership(table):
    if (
        not {"module", "gene"} <= set(table)
        or table.empty
        or table[["module", "gene"]].isna().any().any()
    ):
        raise ValueError("Provide module,gene membership")
    return table.groupby("module").gene.agg(set).to_dict()


def score(before, after, modules, min_coverage=0.6):
    if not 0 < min_coverage <= 1:
        raise ValueError("Coverage must be in (0,1]")
    frames = (after,) if before is None else (before, after)
    for frame in frames:
        if frame.id.duplicated().any() or frame.id.isna().any():
            raise ValueError("Duplicate or missing ID")
    b = after.set_index("id").astype(float)
    a = None if before is None else before.set_index("id")
    if a is not None:
        if set(a.index) != set(b.index) or set(a.columns) != set(b.columns):
            raise ValueError("Supply paired IDs and a fixed gene background")
        a = a.astype(float)
        b = b.loc[a.index, a.columns]
    if (a is not None and not np.isfinite(a.values).all()) or not np.isfinite(
        b.values
    ).all():
        raise ValueError("Missing expression")
    delta = b.rank(axis=1, pct=True)
    if a is not None:
        delta -= a.rank(axis=1, pct=True)
    out = {}
    qc = []
    for module, genes in membership(modules).items():
        keep = sorted(genes & set(delta))
        cov = len(keep) / len(genes)
        if cov >= min_coverage:
            out["module__" + module] = delta[keep].mean(axis=1)
        qc.append((module, len(genes), len(keep), cov, cov >= min_coverage))
    return pd.DataFrame(out, index=b.index).reset_index(), pd.DataFrame(
        qc, columns="module total observed coverage eligible".split()
    )


def enrich(modules, evidence):
    # Each independent contrast must include its tested background, not just hits.
    req = ["modality", "contrast", "gene", "hit"]
    if (
        evidence.empty
        or not set(req) <= set(evidence)
        or evidence[req].isna().any().any()
        or not set(evidence.hit) <= {0, 1}
        or evidence.duplicated(req[:3]).any()
    ):
        raise ValueError(
            "Supply unique modality,contrast,gene,hit (0/1) rows including background"
        )
    sets = membership(modules)
    rows = []
    for (mod, contrast), part in evidence.groupby(["modality", "contrast"]):
        genes = set(part.gene)
        hits = set(part.loc[part.hit == 1, "gene"])
        if len(genes) == len(hits):
            raise ValueError("Hit-only lists lack a measured background")
        for label, geneset in sets.items():
            measured = geneset & genes
            overlap = measured & hits
            p = (
                hypergeom.sf(len(overlap) - 1, len(genes), len(hits), len(measured))
                if measured
                else np.nan
            )
            rows.append(
                [
                    mod,
                    contrast,
                    label,
                    len(genes),
                    len(hits),
                    len(measured),
                    len(overlap),
                    p,
                    ";".join(sorted(overlap)),
                ]
            )
    df = pd.DataFrame(
        rows,
        columns="modality contrast module universe hits tested_members overlap p genes".split(),
    )
    valid = df.p.notna()
    df["q"] = np.nan
    if valid.any():
        df.loc[valid, "q"] = false_discovery_control(
            df.loc[valid, "p"].values, method="bh"
        )
    return df.sort_values("q")
