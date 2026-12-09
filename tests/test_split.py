import numpy as np
import pytest

from cell_type_annotation.split import split_by_expression, subcluster


def test_split_by_expression(adata):
    split_by_expression(adata, "leiden", "0", ["CD4"], layer="counts")
    sizes = adata.obs["leiden"].value_counts()
    assert (sizes["0.0"], sizes["0.1"]) == (36, 4)
    assert list(adata.obs["leiden"].cat.categories) == ["0.0", "0.1", "1", "2", "3"]


def test_split_errors(adata):
    with pytest.raises(ValueError, match="no cluster 9"):
        split_by_expression(adata, "leiden", "9", ["CD4"])
    with pytest.raises(ValueError, match="not in the data"):
        subcluster(adata, "leiden", "0", genes=["CD4", "XYZ"])


def test_subcluster_deterministic(adata):
    rng = np.random.default_rng(0)
    adata.X = adata.X + rng.random(adata.shape)  # every cell different
    first = adata.copy()
    subcluster(first, "leiden", "0", genes=["CD3E", "CD4", "CD8A"], resolution=1.0)
    second = adata.copy()
    subcluster(second, "leiden", "0", genes=["CD3E", "CD4", "CD8A"], resolution=1.0)
    assert (first.obs["leiden"] == second.obs["leiden"]).all()
    parts = first.obs["leiden"].astype(str)
    assert parts[parts.str.startswith("0.")].nunique() >= 2
    assert set(parts[~parts.str.startswith("0.")]) == {"1", "2", "3"}
