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


def _local(**changes):
    content = {
        "extends": "markers.yaml",
        "scope": "a toy panel",
        "structures": {"Head/Tail": {"id": None, "part_of": "Body", "any_of": ["Head", "Tail"]}},
        "markers": [
            {
                "gene": "CD8B",
                "marks": "CD8 T cell",
                "in_cell_types": ["T cell"],
                "proxy_for": "CD8A",
                "analysis": {"script": "s.py", "result": "r.csv", "finding": "CD8B follows CD8A in the reference"},
            }
        ],
        "excludes": [{"gene": "GYPA", "marks": "Erythrocyte", "why": "not on the panel"}],
    }
    return content | changes


@pytest.fixture()
def repo(tmp_path, write):
    (tmp_path / ".git").mkdir()
    write("markers.yaml", MARKERS)
    return tmp_path


def test_local_file(repo, write):
    merged = mk.read(write("local.yaml", _local()))
    assert merged["scope"] == "a toy panel"
    assert merged["central_scope"] == "toy blood"
    assert "Head/Tail" in merged["structures"]
    assert "T cell" in merged["cell_types"]
    table = mk.claims(merged)
    assert "GYPA" not in set(table["gene"])
    assert table.set_index("gene").loc["CD8B", ["proxy_for", "source"]].tolist() == ["CD8A", "local"]
    assert table.set_index("gene").loc["HBB", "source"] == "central"


@pytest.mark.parametrize(
    ("changes", "message"),
    [
        ({"cell_types": {"T cell": {"id": None}}}, "cell_types T cell: in the central file already"),
        ({"excludes": [{"gene": "XYZ", "marks": "B cell", "why": "-"}]}, "excludes XYZ marks B cell: no claim"),
        ({"structures": {"Head/Liver": {"id": None, "any_of": ["Head", "Liver"]}}}, "any_of Liver is no term"),
    ],
)
def test_local_file_rejects(repo, write, changes, message):
    with pytest.raises(ValueError, match=message):
        mk.read(write("local.yaml", _local(**changes)))


def test_local_file_extends_the_central_file_only(repo, write):
    write("local.yaml", _local())
    with pytest.raises(ValueError, match="extends another file"):
        mk.read(write("local2.yaml", _local(extends="local.yaml", structures={}, markers=[], excludes=[])))


def test_claim_needs_refs_or_proxy(write):
    import jsonschema

    content = copy.deepcopy(MARKERS)
    del content["markers"][0]["refs"]
    with pytest.raises(jsonschema.ValidationError):
        mk.read(write("markers.yaml", content))


def test_combined_term(repo, write):
    merged = mk.read(write("local.yaml", _local()))
    assert mk.members(merged, "Head/Tail") == ["Head", "Tail"]
    assert mk.members(merged, "Head") == ["Head"]
    assert mk.related(merged, "Head/Tail", "Head")
    assert mk.related(merged, "Body", "Head/Tail")
    assert not mk.related(merged, "Head/Tail", "Dorsal")


def test_combined_term_in_the_project_file(write):
    content = copy.deepcopy(MARKERS)
    content["structures"]["Head/Tail"] = {"id": None, "part_of": "Body", "any_of": ["Head", "Tail"]}
    markers = mk.read(write("markers.yaml", content))
    assert mk.related(markers, "Head/Tail", "Tail")
