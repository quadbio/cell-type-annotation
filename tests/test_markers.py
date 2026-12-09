import copy

import pytest

from cell_type_annotation import markers as mk
from conftest import MARKERS


def test_read_valid(markers):
    assert markers["scope"] == "toy blood"


def test_dates_stay_strings(tmp_path):
    path = tmp_path / "x.yaml"
    path.write_text("date: 2026-12-09\n")
    assert mk.load_yaml(path) == {"date": "2026-12-09"}


@pytest.mark.parametrize(
    ("change", "message"),
    [
        (lambda m: m["cell_types"]["T cell"].update(is_a="Lymphocyte"), "parent Lymphocyte is no term"),
        (lambda m: m["structures"]["Head"].update(is_a="Body"), "belongs to another section"),
        (lambda m: m["markers"].append({"gene": "X", "marks": "Liver", "refs": ["doe2020"]}), "Liver is no term"),
        (lambda m: m["markers"][1].update(in_cell_types=["Neuron"]), "Neuron is no term of cell_types"),
        (lambda m: m["markers"][0].update(refs=["roe2021"]), "no reference roe2021"),
        (lambda m: m["markers"].append(dict(m["markers"][0])), "duplicate claim"),
        (lambda m: m["states"].update({"T cell": {"id": None}}), "in both cell_types and states"),
        (lambda m: m["cell_types"]["Immune cell"].update(is_a="CD4 T cell"), "cycle"),
    ],
)
def test_read_rejects(write, change, message):
    content = copy.deepcopy(MARKERS)
    change(content)
    with pytest.raises(ValueError, match=message):
        mk.read(write("markers.yaml", content))


def test_schema_rejects_missing_scope(write):
    import jsonschema

    content = {k: v for k, v in MARKERS.items() if k != "scope"}
    with pytest.raises(jsonschema.ValidationError):
        mk.read(write("markers.yaml", content))


def test_trees(markers):
    assert mk.above(markers, "CD4 T cell") == ["CD4 T cell", "T cell", "Immune cell"]
    assert mk.above(markers, "nothing") == []
    assert mk.related(markers, "Immune cell", "CD8 T cell")
    assert not mk.related(markers, "CD4 T cell", "CD8 T cell")
    assert mk.section(markers, "Dorsal") == "structures"


def test_claims(markers):
    table = mk.claims(markers, term="Erythrocyte")
    assert table["gene"].tolist() == ["HBB", "GYPA"]
    assert mk.claims(markers, gene="CD4").loc[0, "in_cell_types"] == "T cell"
