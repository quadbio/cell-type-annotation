"""Splitting a cluster that holds mixed identities."""

from collections.abc import Sequence

import anndata as ad
import numpy as np
import pandas as pd

from cell_type_annotation._settings import settings


def natural(cluster: str) -> list:
    """Sort key for cluster names: '2' before '10', '3.1' after '3'."""
    return [(0, int(x), "") if x.isdigit() else (1, 0, x) for x in cluster.split(".")]


def _relabel(adata: ad.AnnData, key: str, cells: pd.Index, parts: pd.Series, min_cells: int | None) -> None:
    min_cells = settings.min_cells if min_cells is None else min_cells
    sizes = parts.value_counts()
    if small := sizes[sizes < min_cells].to_dict():
        raise ValueError(
            f"parts with fewer than {min_cells} cells: {small}; split coarser, or set min_cells with a reason"
        )
    labels = adata.obs[key].astype(str)
    labels[cells] = parts.to_numpy()
    order = sorted(labels.unique(), key=natural)
    adata.obs[key] = pd.Categorical(labels, order)


def subcluster(
    adata: ad.AnnData,
    key: str,
    cluster: str,
    *,
    genes: Sequence[str] | None = None,
    n_top_genes: int | None = None,
    resolution: float | None = None,
    seed: int | None = None,
    min_cells: int | None = None,
    stored: pd.Series | None = None,
    layer: str | None = None,
) -> None:
    """Split one cluster of ``adata.obs[key]`` in place into ``<cluster>.0``, ``<cluster>.1``, ... (largest first).

    Leiden on a kNN graph of the cluster's own cells, on the PCA of its ``n_top_genes`` most variable genes, or of
    ``genes`` where the split is to follow genes informative for it. ``layer`` holds log-normalized expression
    (default ``X``). Arguments left out take their value from ``settings``; a part smaller than ``min_cells`` fails.

    Leiden's parts can differ between CPU types, so a split is computed once and then read: ``stored``, each cell's
    cluster from an earlier run, gives the parts where it has them for every cell of the cluster.
    """
    import scanpy as sc

    n_top_genes = settings.n_top_genes if n_top_genes is None else n_top_genes
    resolution = settings.resolution if resolution is None else resolution
    seed = settings.seed if seed is None else seed

    cells = adata.obs_names[adata.obs[key].astype(str) == cluster]
    if len(cells) == 0:
        raise ValueError(f"no cluster {cluster} in obs[{key!r}]")
    if stored is not None:
        known = stored.reindex(cells).astype(str)
        if known.str.startswith(cluster + ".").all():
            depth = cluster.count(".") + 2  # the parts' number of fields; a later split's parts are cut back to them
            _relabel(adata, key, cells, known.str.split(".").str[:depth].str.join("."), min_cells)
            return
    sub = ad.AnnData(
        X=adata[cells].X if layer is None else adata[cells].layers[layer], var=pd.DataFrame(index=adata.var_names)
    )
    if genes is None:
        sc.pp.highly_variable_genes(sub, n_top_genes=min(n_top_genes, sub.n_vars))
    else:
        if missing := sorted(set(genes) - set(sub.var_names)):
            raise ValueError(f"genes not in the data: {missing}")
        sub.var["highly_variable"] = sub.var_names.isin(genes)
    sub = sub[:, sub.var["highly_variable"].to_numpy()].copy()
    sc.pp.pca(sub, n_comps=min(50, sub.n_obs - 1, sub.n_vars - 1), random_state=seed)
    sc.pp.neighbors(sub, random_state=seed)
    sc.tl.leiden(sub, resolution=resolution, flavor="igraph", n_iterations=2, random_state=seed)
    _relabel(adata, key, cells, cluster + "." + sub.obs["leiden"].astype(str), min_cells)


def split_by_expression(
    adata: ad.AnnData,
    key: str,
    cluster: str,
    genes: Sequence[str],
    *,
    min_counts: float = 1,
    min_cells: int | None = None,
    layer: str | None = None,
) -> None:
    """Split one cluster in place along markers: ``<cluster>.0`` has at least ``min_counts`` of any of ``genes``.

    ``<cluster>.1`` holds the other cells. ``layer`` holds counts (default ``X``). A part smaller than ``min_cells``
    (default: ``settings``) fails.
    """
    cells = adata.obs_names[adata.obs[key].astype(str) == cluster]
    if len(cells) == 0:
        raise ValueError(f"no cluster {cluster} in obs[{key!r}]")
    if missing := sorted(set(genes) - set(adata.var_names)):
        raise ValueError(f"genes not in the data: {missing}")
    sub = adata[cells, list(genes)]
    values = sub.X if layer is None else sub.layers[layer]
    values = values.toarray() if hasattr(values, "toarray") else np.asarray(values)
    has = (values >= min_counts).any(axis=1)
    _relabel(adata, key, cells, pd.Series(np.where(has, f"{cluster}.0", f"{cluster}.1"), index=cells), min_cells)
