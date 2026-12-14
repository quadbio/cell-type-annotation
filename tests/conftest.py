import anndata as ad
import numpy as np
import pandas as pd
import pytest
import yaml

from cell_type_annotation import settings

#: cluster -> cells; and gene -> the number of cells of each cluster that have it (the first n cells).
CLUSTERS = {"0": 40, "1": 30, "2": 20, "3": 10}
DETECTED = {
    "CD3E": {"0": 40, "1": 30, "2": 0, "3": 1},
    "CD4": {"0": 36, "1": 3, "2": 0, "3": 0},
    "CD8A": {"0": 2, "1": 27, "2": 0, "3": 0},
    "MS4A1": {"0": 0, "1": 0, "2": 18, "3": 0},
    "MKI67": {"0": 0, "1": 15, "2": 0, "3": 0},
    "HBB": {"0": 0, "1": 0, "2": 0, "3": 9},
}

MARKERS = {
    "scope": "toy blood",
    "cell_types": {
        "Immune cell": {"id": "CL:0000738"},
        "T cell": {"id": "CL:0000084", "is_a": "Immune cell"},
        "CD4 T cell": {"id": "CL:0000624", "is_a": "T cell"},
        "CD8 T cell": {"id": "CL:0000625", "is_a": "T cell"},
        "B cell": {"id": "CL:0000236", "is_a": "Immune cell"},
        "Erythrocyte": {"id": "CL:0000232"},
    },
    "structures": {
        "Body": {"id": None},
        "Head": {"id": None, "part_of": "Body"},
        "Tail": {"id": None, "part_of": "Body"},
        "Dorsal": {"id": None, "part_of": "Body", "crosses": True},
        "Ventral": {"id": None, "part_of": "Body", "crosses": True},
    },
    "states": {"cycling": {"id": None}},
    "references": {"doe2020": {"doi": "10.1000/example", "cite": "Doe et al., J Ex 2020"}},
    "markers": [
        {"gene": "CD3E", "marks": "T cell", "refs": ["doe2020"]},
        {"gene": "CD4", "marks": "CD4 T cell", "in_cell_types": ["T cell"], "refs": ["doe2020"]},
        {"gene": "CD8A", "marks": "CD8 T cell", "in_cell_types": ["T cell"], "refs": ["doe2020"]},
        {"gene": "MS4A1", "marks": "B cell", "refs": ["doe2020"]},
        {"gene": "MKI67", "marks": "cycling", "refs": ["doe2020"]},
        {"gene": "HBB", "marks": "Erythrocyte", "refs": ["doe2020"]},
        {"gene": "GYPA", "marks": "Erythrocyte", "refs": ["doe2020"]},
        {"gene": "CD8A", "marks": "Head", "in_cell_types": ["T cell"], "refs": ["doe2020"]},
    ],
}


@pytest.fixture()
def adata():
    cluster = [c for c, n in CLUSTERS.items() for _ in range(n)]
    counts = np.zeros((len(cluster), len(DETECTED)))
    start = 0
    for c, n in CLUSTERS.items():
        for j, gene in enumerate(DETECTED):
            counts[start : start + DETECTED[gene][c], j] = 2
        start += n
    obs = pd.DataFrame(
        {"leiden": pd.Categorical(cluster), "phase": ["S" if i % 2 else "G1" for i in range(len(cluster))]}
    )
    obs["total_counts"] = counts.sum(axis=1)
    obs.index = obs.index.astype(str)
    a = ad.AnnData(X=np.log1p(counts), obs=obs, var=pd.DataFrame(index=list(DETECTED)))
    a.layers["counts"] = counts
    return a


@pytest.fixture()
def write(tmp_path):
    """Write a dict as YAML to ``tmp_path / name`` and return the path."""

    def _write(name, content):
        path = tmp_path / name
        path.write_text(yaml.safe_dump(content, sort_keys=False))
        return path

    return _write


@pytest.fixture()
def markers(write):
    from cell_type_annotation import markers as mk

    return mk.read(write("markers.yaml", MARKERS))


def l1(**changes):
    """A first level whose numbers match ``adata``."""
    content = {
        "vocabulary": "markers.yaml",
        "adds": "the broad cell type",
        "terms": "cell_types",
        "calls": [
            {
                "clusters": ["0", "1"],
                "cells": [40, 30],
                "label": "T cell",
                "markers": {"T cell": {"CD3E": [100, 100]}},
            },
            {"clusters": ["2"], "cells": [20], "label": "B cell", "markers": {"B cell": {"MS4A1": [90]}}},
            {
                "clusters": ["3"],
                "cells": [10],
                "label": "Erythrocyte",
                "markers": {"Erythrocyte": {"HBB": [90]}},
            },
        ],
    }
    return content | changes


@pytest.fixture(autouse=True)
def small_parts():
    """The toy clusters are tiny: let a split make parts of any size, and restore the setting afterwards."""
    before = settings.min_cells
    settings.min_cells = 1
    yield
    settings.min_cells = before
