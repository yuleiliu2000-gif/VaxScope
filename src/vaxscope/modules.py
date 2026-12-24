"""Three-tier immunological module engineering & automated functional annotation.

Tier 1: Prior Blood Transcription Modules (BTM) scored via within-sample ranks.
Tier 2: Single-sample unsupervised clustered gene sets, aligned strictly inside
        training folds by cross-donor co-clustering affinity into locked modules.
Tier 3: Multi-sample unsupervised co-expression gene sets discovered strictly
        inside training folds and locked for held-out or n=1 projection.
"""

from __future__ import annotations

import numpy as np
import pandas as pd
from scipy.cluster.hierarchy import fcluster, linkage
from scipy.spatial.distance import squareform
from scipy.stats import false_discovery_control, hypergeom
from sklearn.cluster import KMeans


def score_gene_sets(
    rank_mat: pd.DataFrame,
    gene_sets: dict[str, list[str] | set[str]],
    prefix: str = "module__",
    min_genes: int = 5,
    min_coverage: float = 0.6,
) -> tuple[pd.DataFrame, pd.DataFrame]:
    """Score gene sets on a participant-by-gene within-sample rank (or delta) matrix."""
    available = set(rank_mat.columns)
    cols = {}
    qc = []
    for name, members in gene_sets.items():
        mset = set(members)
        if not mset:
            continue
        keep = sorted(mset & available)
        cov = len(keep) / len(mset)
        ok = len(keep) >= min_genes and cov >= min_coverage
        if ok:
            cols[f"{prefix}{name}"] = rank_mat[keep].mean(axis=1)
        qc.append((name, len(mset), len(keep), cov, ok))
    scored = pd.DataFrame(cols, index=rank_mat.index)
    qc_df = pd.DataFrame(qc, columns=["module", "total", "observed", "coverage", "eligible"])
    return scored, qc_df


def _select_candidate_genes(
    train_mat: pd.DataFrame,
    max_genes: int = 1200,
    min_std: float = 1e-8,
) -> list[str]:
    """Select informative genes strictly inside the training fold (label-free)."""
    std = train_mat.std(axis=0).fillna(0.0)
    valid = std[std > min_std]
    if valid.empty:
        return list(train_mat.columns[:max_genes])
    if len(valid) <= max_genes:
        return list(valid.index)
    return list(valid.sort_values(ascending=False).index[:max_genes])


def single_sample_cluster_assignments(
    sample_profiles: np.ndarray,
    n_clusters: int = 8,
    seed: int = 42,
) -> np.ndarray:
    """Unsupervised per-sample clustering of genes using only a single sample's profile.

    Parameters
    ----------
    sample_profiles : np.ndarray of shape (n_genes, d)
        d=1 for single-visit within-sample rank, or d=2 for paired (rank_D0, delta_rank).
    """
    n_genes = sample_profiles.shape[0]
    k = max(2, min(n_clusters, n_genes // 5))
    x = np.asarray(sample_profiles, dtype=float)
    if x.ndim == 1:
        x = x[:, None]
    std = x.std(axis=0)
    std[std == 0] = 1.0
    xz = (x - x.mean(axis=0)) / std
    if xz.shape[1] == 1:
        # Fast exact 1D quantile-initialized KMeans per sample (deterministic, no label info)
        qs = np.linspace(0.05, 0.95, k)
        init = np.quantile(xz[:, 0], qs)[:, None]
        if np.unique(init).size < k:
            init = "k-means++"
        km = KMeans(n_clusters=k, init=init, n_init=1, max_iter=30, random_state=seed)
    else:
        km = KMeans(n_clusters=k, n_init=3, max_iter=50, random_state=seed)
    return km.fit_predict(xz)


def fit_single_sample_modules(
    train_rank: pd.DataFrame,
    train_base_rank: pd.DataFrame | None = None,
    max_genes: int = 1000,
    per_sample_k: int = 8,
    n_modules: int = 16,
    min_genes: int = 5,
    seed: int = 42,
) -> dict[str, list[str]]:
    """Build Tier-2 single-sample clustered modules strictly inside a training fold.

    Step 1: Each training sample independently clusters its own genes without labels.
    Step 2: Cross-sample gene co-clustering affinity aligns per-sample clusters into
            shared, locked supplementary modules (sclust__SC1..SCm) that can be
            projected onto held-out or n=1 samples without refitting.
    """
    genes = _select_candidate_genes(train_rank, max_genes=max_genes)
    if len(genes) < max(15, min_genes * 2):
        return {}
    mat = train_rank[genes].to_numpy(float)
    base = train_base_rank[genes].to_numpy(float) if train_base_rank is not None else None
    n_samples, n_genes = mat.shape
    co_cluster = np.zeros((n_genes, n_genes), dtype=np.float32)

    for i in range(n_samples):
        prof = np.column_stack([base[i], mat[i]]) if base is not None else mat[i][:, None]
        labels = single_sample_cluster_assignments(prof, n_clusters=per_sample_k, seed=seed + i)
        # Accumulate indicator matrix M @ M.T efficiently
        k_actual = int(labels.max()) + 1
        oh = np.zeros((n_genes, k_actual), dtype=np.float32)
        oh[np.arange(n_genes), labels] = 1.0
        co_cluster += oh @ oh.T

    co_cluster /= max(1, n_samples)
    np.fill_diagonal(co_cluster, 1.0)
    dist = np.clip(1.0 - co_cluster, 0.0, 1.0)
    np.fill_diagonal(dist, 0.0)
    condensed = squareform(dist, checks=False)
    Z = linkage(condensed, method="average")
    k_mod = max(2, min(n_modules, n_genes // max(min_genes, 5)))
    cl = fcluster(Z, t=k_mod, criterion="maxclust")

    modules: dict[str, list[str]] = {}
    idx = 1
    for cid in range(1, k_mod + 1):
        members = [genes[j] for j in range(n_genes) if cl[j] == cid]
        if len(members) >= min_genes:
            modules[f"SC{idx}"] = sorted(members)
            idx += 1
    return modules


def fit_multi_sample_modules(
    train_rank: pd.DataFrame,
    max_genes: int = 1000,
    n_modules: int = 16,
    min_genes: int = 5,
) -> dict[str, list[str]]:
    """Build Tier-3 multi-sample co-expression modules strictly inside a training fold.

    Uses label-free gene-gene Pearson correlation across training samples followed by
    average-linkage hierarchical clustering, locking gene lists for held-out/n=1 scoring.
    """
    genes = _select_candidate_genes(train_rank, max_genes=max_genes)
    if len(genes) < max(15, min_genes * 2) or len(train_rank) < 4:
        return {}
    mat = train_rank[genes].to_numpy(float)
    corr = np.corrcoef(mat, rowvar=False)
    corr = np.nan_to_num(corr, nan=0.0, posinf=0.0, neginf=0.0)
    corr = np.clip(corr, -1.0, 1.0)
    dist = np.clip(1.0 - corr, 0.0, 2.0)
    np.fill_diagonal(dist, 0.0)
    condensed = squareform(dist, checks=False)
    Z = linkage(condensed, method="average")
    k_mod = max(2, min(n_modules, len(genes) // max(min_genes, 5)))
    cl = fcluster(Z, t=k_mod, criterion="maxclust")

    modules: dict[str, list[str]] = {}
    idx = 1
    for cid in range(1, k_mod + 1):
        members = [genes[j] for j in range(len(genes)) if cl[j] == cid]
        if len(members) >= min_genes:
            modules[f"MC{idx}"] = sorted(members)
            idx += 1
    return modules


def load_gmt(path) -> dict[str, set[str]]:
    """Load a standard GMT gene-set library (Reactome / GO / BTM)."""
    sets: dict[str, set[str]] = {}
    with open(path, encoding="utf-8", errors="ignore") as fh:
        for line in fh:
            parts = line.rstrip("\n").split("\t")
            if len(parts) >= 3:
                name = parts[0].strip()
                genes = {g.strip() for g in parts[2:] if g.strip()}
                if genes:
                    sets[name] = genes
    return sets


def annotate_modules(
    modules: dict[str, list[str] | set[str]],
    reference_sets: dict[str, set[str]],
    universe: set[str],
    min_overlap: int = 2,
    top_n: int = 3,
) -> pd.DataFrame:
    """Automated hypergeometric functional annotation with global BH FDR correction."""
    univ = set(universe)
    N = len(univ)
    if N == 0 or not modules or not reference_sets:
        return pd.DataFrame(
            columns=[
                "module", "module_size", "term", "term_size",
                "overlap", "gene_ratio", "p", "q", "overlap_genes",
            ]
        )
    ref_filtered = {
        term: (genes & univ)
        for term, genes in reference_sets.items()
        if len(genes & univ) >= 3
    }
    rows = []
    for mod, mgenes in modules.items():
        mset = set(mgenes) & univ
        if not mset:
            continue
        m_size = len(mset)
        for term, tset in ref_filtered.items():
            ov = mset & tset
            if len(ov) < min_overlap:
                continue
            p = float(hypergeom.sf(len(ov) - 1, N, len(tset), m_size))
            rows.append(
                (
                    mod,
                    m_size,
                    term,
                    len(tset),
                    len(ov),
                    len(ov) / m_size,
                    p,
                    ";".join(sorted(ov)[:12]),
                )
            )
    if not rows:
        return pd.DataFrame(
            columns=[
                "module", "module_size", "term", "term_size",
                "overlap", "gene_ratio", "p", "q", "overlap_genes",
            ]
        )
    df = pd.DataFrame(
        rows,
        columns=[
            "module", "module_size", "term", "term_size",
            "overlap", "gene_ratio", "p", "overlap_genes",
        ],
    )
    df["q"] = false_discovery_control(df["p"].to_numpy(float), method="bh")
    df = df.sort_values(["module", "q", "p"]).groupby("module", sort=False).head(top_n)
    return df.reset_index(drop=True)
