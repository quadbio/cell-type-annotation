import copy

import jsonschema
import pytest

from cell_type_annotation import level as lv
from cell_type_annotation import markers as mk
from conftest import MARKERS, l1


def l2(**changes):
    """A second level, splitting nothing, labelling the T cells finer; numbers match ``adata``."""
    content = {
        "vocabulary": "markers.yaml",
        "adds": "the T-cell subtype",
        "terms": "cell_types",
        "follows": "L1",
        "calls": [
            {"clusters": ["0"], "cells": [40], "label": "CD4 T cell", "markers": {"CD4 T cell": {"CD4": [90]}}},
            {
                "clusters": ["1"],
                "cells": [30],
                "label": "CD8 T cell",
                "state": "cycling",
                "markers": {"CD8 T cell": {"CD8A": [90]}, "cycling": {"MKI67": [50]}},
            },
        ],
    }
    return content | changes


def test_apply_follows(adata, markers, write):
    labels = lv.apply(adata, "leiden", [write("L1.yaml", l1()), write("L2.yaml", l2())], markers)
    per = labels.groupby("cluster").first()
    assert per["L1"].tolist() == ["T cell", "T cell", "B cell", "Erythrocyte"]
    assert per["L2"].tolist() == ["CD4 T cell", "CD8 T cell (cycling)", "B cell", "Erythrocyte"]
    assert "_cta_cluster" not in adata.obs


def test_apply_errors(adata, markers, write):
    calls = l1()["calls"][:2]
    with pytest.raises(ValueError, match=r"clusters \['3'\] have no call"):
        lv.apply(adata, "leiden", [write("L1.yaml", l1(calls=calls))], markers)
    twice = l1(calls=[*l1()["calls"], l1()["calls"][1] | {"rationale": "Another reason."}])
    with pytest.raises(ValueError, match="cluster 2 is in two calls"):
        lv.apply(adata, "leiden", [write("L1.yaml", twice)], markers)
    with pytest.raises(ValueError, match="follows L0"):
        lv.apply(adata, "leiden", [write("L2.yaml", l2(follows="L0"))], markers)


def test_split_inherits(adata, markers, write):
    split = {"0": {"reason": "CD4 in a part", "expression": {"genes": ["CD4"]}, "parts": {"0.0": 36, "0.1": 4}}}
    calls = [{"clusters": ["0.1"], "cells": [4], "label": "CD8 T cell"}]
    labels = lv.apply(
        adata, "leiden", [write("L1.yaml", l1()), write("L2.yaml", l2(splits=split, calls=calls))], markers
    )
    per = labels.groupby("cluster").first()
    assert per.loc["0.0", "L1"] == per.loc["0.1", "L1"] == "T cell"
    assert per.loc["0.0", "L2"] == "T cell"
    assert per.loc["0.1", "L2"] == "CD8 T cell"
    lv.check(adata, labels, write("L1.yaml", l1()), markers)  # L1 against its own clusters, before the split
    wrong = {"0": split["0"] | {"parts": {"0.0": 30, "0.1": 10}}}
    with pytest.raises(ValueError, match="split of 0"):
        lv.apply(adata, "leiden", [write("L1.yaml", l1()), write("L2.yaml", l2(splits=wrong, calls=calls))], markers)


def test_apply_reads_stored_splits(adata, markers, write):
    # the parts of a Leiden split are read from an earlier run, and still checked against the level file
    stored = adata.obs["leiden"].astype(str)
    stored[stored == "0"] = ["0.0"] * 30 + ["0.1"] * 10
    split = {"0": {"reason": "two kinds", "leiden": {"resolution": 1.0}, "parts": {"0.0": 30, "0.1": 10}}}
    calls = [{"clusters": ["0.1"], "cells": [10], "label": "CD8 T cell"}]
    paths = [write("L1.yaml", l1()), write("L2.yaml", l2(splits=split, calls=calls))]
    labels = lv.apply(adata, "leiden", paths, markers, stored=stored)
    assert (labels["cluster"] == stored).all()
    stored[stored == "0.1"] = "0.0"  # an earlier run that disagrees with the level file
    with pytest.raises(ValueError, match="split of 0"):
        lv.apply(adata, "leiden", paths, markers, stored=stored)


def test_read_rejects(markers, write):
    call = {"clusters": ["2"], "cells": [20], "label": "B cell", "markers": {"B cell": {"CD3E": [0]}}}
    with pytest.raises(ValueError, match="CD3E is no claim of the marker file for B cell"):
        lv.read(write("L1.yaml", l1(calls=[call])), markers)
    call = {"clusters": ["2"], "cells": [20], "label": "B cell", "markers": {"T cell": {"CD3E": [0]}}}
    with pytest.raises(ValueError, match="neither related to the label"):
        lv.read(write("L1.yaml", l1(calls=[call])), markers)
    call = {"clusters": ["2"], "cells": [20, 1], "label": "Liver", "state": "sleepy"}
    with pytest.raises(ValueError, match="(?s)2 numbers under cells.*Liver is no term.*sleepy is no term"):
        lv.read(write("L1.yaml", l1(calls=[call])), markers)


def test_read_rejects_calls_alike(markers, write):
    # two calls that differ in their clusters and numbers only are one call; a reason of its own makes a second one
    first = {"clusters": ["0"], "cells": [40], "label": "T cell", "markers": {"T cell": {"CD3E": [90]}}}
    second = first | {"clusters": ["1"], "cells": [30], "markers": {"T cell": {"CD3E": [80]}}}
    with pytest.raises(ValueError, match=r"call 2 \(T cell: 1\): same label and reason as call 1"):
        lv.read(write("L1.yaml", l1(calls=[first, second])), markers)
    lv.read(write("L1.yaml", l1(calls=[first, second | {"uncertain": ["weak_markers"]}])), markers)
    lv.read(write("L1.yaml", l1(calls=[first, second | {"rationale": "Why these are apart."}])), markers)


def test_show_and_colors(markers, write):
    figure = {"show": {"T cell": ["CD3E", "CD8A"], "cycling": ["MKI67"]}, "colors": {"T cell": "#1f77b4"}}
    lv.read(write("L1.yaml", l1() | figure), markers)
    with pytest.raises(ValueError, match="show: Liver is no term"):
        lv.read(write("L1.yaml", l1() | {"show": {"Liver": ["ALB"]}}), markers)
    with pytest.raises(jsonschema.ValidationError):
        lv.read(write("L1.yaml", l1() | {"colors": {"T cell": "blue"}}), markers)


def _labels(adata, markers, write, *levels):
    paths = [write(f"L{i + 1}.yaml", content) for i, content in enumerate(levels)]
    return paths, lv.apply(adata, "leiden", paths, markers)


def test_check_passes(adata, markers, write):
    paths, labels = _labels(adata, markers, write, l1(), l2())
    lv.check(adata, labels, paths[0], markers)
    statements = lv.check(adata, labels, paths[1], markers)
    cd4 = statements[(statements["evidence"] == "CD4") & (statements["statement"] == "markers")]
    assert cd4[["value", "cell_type_in_scope"]].values.tolist() == [[90, True]]
    erythrocyte = lv.check(adata, labels, paths[0], markers)
    uncited = erythrocyte[erythrocyte["statement"] == "uncited"]
    assert uncited["evidence"].tolist() == ["GYPA"]  # a claim for the label, not cited, not measured
    assert uncited["value"].isna().all()


def test_check_numbers(adata, markers, write):
    content = l1()
    content["calls"][0]["cells"] = [40, 31]
    content["calls"][1]["markers"]["B cell"]["MS4A1"] = [80]
    paths, labels = _labels(adata, markers, write, l1())
    paths = [write("L1.yaml", content)]
    with pytest.raises(ValueError, match=r"(?s)cells: \[40, 30\].*MS4A1: \[90\]"):
        lv.check(adata, labels, paths[0], markers)


def test_check_leaves_question_marks_to_the_annotator(adata, markers, write):
    # an open alternative and a missing marker of the label, with and without a question mark: both pass
    content = l2()
    content["calls"][0]["lacks"] = {"T cell": {"CD3E": [100]}}
    content["calls"][0]["markers"]["CD8 T cell"] = {"CD8A": [5]}
    content["calls"][0]["alternatives"] = {"CD8 T cell": {"open": "a few cells have CD8A"}}
    paths, labels = _labels(adata, markers, write, l1(), content)
    lv.check(adata, labels, paths[1], markers)
    content["calls"][0]["uncertain"] = ["competing"]
    paths, labels = _labels(adata, markers, write, l1(), content)
    assert labels.groupby("cluster")["L2_uncertain"].first().to_dict()["0"]
    lv.check(adata, labels, paths[1], markers)


def test_check_scope(adata, markers, write):
    # CD8A marks the head among T cells only; cluster 2 is a B cell at L1
    head = {
        "vocabulary": "markers.yaml",
        "adds": "the body part",
        "terms": "structures",
        "follows": "L1",
        "calls": [{"clusters": ["1", "2"], "cells": [30, 20], "label": "Head", "markers": {"Head": {"CD8A": [90, 0]}}}],
    }
    paths, labels = _labels(adata, markers, write, l1(), head)
    with pytest.raises(ValueError, match="CD8A marks Head in another context than cluster 2's"):
        lv.check(adata, labels, paths[1], markers)
    head["calls"][0]["uncertain"] = ["out_of_scope"]
    paths, labels = _labels(adata, markers, write, l1(), head)
    statements = lv.check(adata, labels, paths[1], markers)
    assert statements.set_index("cluster")["cell_type_in_scope"].to_dict() == {"1": True, "2": False}
    del head["calls"][0]["uncertain"]

    # a second, independent claim for B cells puts cluster 2 in scope; cluster 1 stays in scope by the first
    extended = copy.deepcopy(MARKERS)
    extended["markers"].append({"gene": "CD8A", "marks": "Head", "in_cell_types": ["B cell"], "refs": ["doe2020"]})
    markers = mk.read(write("markers.yaml", extended))
    paths, labels = _labels(adata, markers, write, l1(), head)
    statements = lv.check(adata, labels, paths[1], markers)
    assert statements.set_index("cluster")["cell_type_in_scope"].to_dict() == {"1": True, "2": True}


def test_draft_passes_check(adata, markers, write):
    observations = {
        "Cycling": {"description": "S phase share", "obs": "phase", "counts": {"Cycling": ["S"]}},
        "Counts": {"description": "median counts", "obs": "total_counts", "statistic": "median"},
    }
    paths, labels = _labels(adata, markers, write, l1(), l2())
    spec = {
        "clusters": ["1"],
        "label": "CD8 T cell",
        "state": "cycling",
        "markers": {"CD8 T cell": ["CD8A"], "cycling": ["MKI67"]},
        "lacks": {"CD4 T cell": ["CD4"]},
        "observed": ["Cycling", "Counts"],
    }
    call = lv.draft(adata, labels["cluster"], spec, observations=observations)
    assert call["cells"] == [30]
    assert call["markers"]["CD8 T cell"] == {"CD8A": [90]}
    assert call["observed"]["Cycling"] == {"Cycling": [50]}
    content = l2(observations=observations)
    content["calls"][1] = call
    paths, labels = _labels(adata, markers, write, l1(), content)
    lv.check(adata, labels, paths[1], markers)
    # the clusters are matched to the cells by name: a reordered series gives the same numbers
    assert lv.draft(adata, labels["cluster"].iloc[::-1], spec, observations=observations) == call


def test_term():
    vocabulary = {"states": {"cycling": {"id": None}}}
    assert lv.term("CD8 T cell (cycling)", vocabulary) == "CD8 T cell"
    assert lv.term("T cell (CD4)", vocabulary) == "T cell (CD4)"  # parentheses of the term's own name
    assert lv.term("T cell (CD4) (cycling)", vocabulary) == "T cell (CD4)"


def test_nesting(adata, markers, write):
    paths, labels = _labels(adata, markers, write, l1(), l2())
    assert lv.nesting(labels, markers).empty
    labels["L3"] = "Head"
    labels["L4"] = labels["cluster"].map({"0": "Dorsal", "1": "Tail", "2": "Head", "3": "Body"})
    labels["L5"] = labels["cluster"].map({"0": "Ventral", "1": "Tail", "2": "Head", "3": "Body"})
    found = lv.nesting(labels, markers)
    # cluster 0: Head with Dorsal or Ventral nests, as these cross; Dorsal and Ventral both cross and do not
    # cluster 1: Head and Tail do not nest, twice; cell types never conflict with structures
    assert sorted(map(tuple, found[["cluster", "label", "other_label"]].values)) == [
        ("0", "Dorsal", "Ventral"),
        ("1", "Head", "Tail"),
        ("1", "Head", "Tail"),
    ]


def test_hierarchy(adata, markers, write):
    paths, labels = _labels(adata, markers, write, l1(), l2())
    labels["L3"] = labels["cluster"].map({"0": "Head", "1": "Tail", "2": "Head", "3": "Body"})
    labels["L4"] = labels["cluster"].map({"0": "Head", "1": "Head", "2": "Head", "3": "Body"})
    # a label kept from the level before is not repeated; the Head of L4 under the Tail of L3 is marked
    assert lv.hierarchy(labels, markers) == "\n".join(
        [
            "L1 T cell  [70 cells; clusters 0, 1]",
            "  L2 CD4 T cell  [40 cells; clusters 0]",
            "    L3 Head  [40 cells; clusters 0]",
            "  L2 CD8 T cell (cycling)  [30 cells; clusters 1]",
            "    L3 Tail  [30 cells; clusters 1]",
            "      L4 Head  [30 cells; clusters 1]  ✗ not within Tail (L3)",
            "L1 B cell  [20 cells; clusters 2]",
            "  L3 Head  [20 cells; clusters 2]",
            "L1 Erythrocyte  [10 cells; clusters 3]",
            "  L3 Body  [10 cells; clusters 3]",
        ]
    )


def test_against_and_combined_labels(adata, write, tmp_path):
    (tmp_path / ".git").mkdir()
    write("central.yaml", MARKERS)
    local = {
        "extends": "central.yaml",
        "scope": "toy",
        "structures": {"Head/Tail": {"id": None, "part_of": "Body", "any_of": ["Head", "Tail"]}},
    }
    markers = mk.read(write("markers.yaml", local))
    against = {"evidence": "CD8A marks the head", "why": "the tail lies next to it", "by": "M", "date": "2026-12-10"}
    part = {
        "vocabulary": "markers.yaml",
        "adds": "the body part",
        "terms": "structures",
        "follows": "L1",
        "calls": [
            {
                "clusters": ["1"],
                "cells": [30],
                "label": "Head/Tail",
                "markers": {"Head": {"CD8A": [90]}},
                "against": [against],
            }
        ],
    }
    paths, labels = _labels(adata, markers, write, l1(), part)
    statements = lv.check(adata, labels, paths[1], markers).set_index("statement")
    assert statements.loc["markers", "relation"] == "a member of the label"
    assert statements.loc["against", "relation"] == "the tail lies next to it (M, 2026-12-10)"
    labels["L3"] = labels["cluster"].map({"0": "Head", "1": "Tail", "2": "Head", "3": "Body"})
    assert lv.nesting(labels, markers).empty  # Head/Tail nests with Tail


def test_gene_sets(adata, write):
    # CD4 or CD8A, both claims for T cells here: cluster 0 has CD4 in 36 of 40 cells, cluster 1 CD8A in 27 of 30
    extended = copy.deepcopy(MARKERS)
    extended["markers"] += [{"gene": g, "marks": "T cell", "refs": ["doe2020"]} for g in ("CD4", "CD8A")]
    markers = mk.read(write("markers.yaml", extended))
    sets = {"CD4 or CD8A": ["CD4", "CD8A"]}
    spec = {"clusters": ["0", "1"], "label": "T cell", "markers": {"T cell": ["CD4 or CD8A", "CD4"]}}
    call = lv.draft(adata, adata.obs["leiden"], spec, gene_sets=sets)
    assert call["markers"]["T cell"] == {"CD4 or CD8A": [90, 90], "CD4": [90, 10]}
    content = l1(gene_sets=sets)
    content["calls"][0] = call
    paths, labels = _labels(adata, markers, write, content)
    statements = lv.check(adata, labels, paths[0], markers)
    assert "CD4 or CD8A" in set(statements["evidence"])
    # a set is within a cluster's context only where every one of its genes is: CD8A marks the head in T cells only
    extended["markers"].append({"gene": "CD3E", "marks": "Head", "refs": ["doe2020"]})
    markers = mk.read(write("markers.yaml", extended))
    head = {
        "vocabulary": "markers.yaml",
        "adds": "the body part",
        "terms": "structures",
        "follows": "L1",
        "gene_sets": {"CD3E or CD8A": ["CD3E", "CD8A"]},
        "calls": [
            {
                "clusters": ["1", "2"],
                "cells": [30, 20],
                "label": "Head",
                "markers": {"Head": {"CD3E or CD8A": [100, 0]}},
            }
        ],
    }
    paths, labels = _labels(adata, markers, write, l1(), head)
    with pytest.raises(ValueError, match="CD3E or CD8A marks Head in another context than cluster 2's"):
        lv.check(adata, labels, paths[1], markers)
    content["calls"][0]["markers"] = {"T cell": {"CD4 or MS4A1": [90, 90]}}
    content["gene_sets"] = {"CD4 or MS4A1": ["CD4", "MS4A1"]}
    with pytest.raises(ValueError, match="MS4A1 is no claim of the marker file for T cell"):
        lv.read(write("L1.yaml", content), markers)


def test_counted_in_full(adata, markers, write):
    phase = {"description": "S phase share", "obs": "phase", "counts": {"Cycling": ["S"]}, "uncounted": []}
    paths, labels = _labels(adata, markers, write, l1(observations={"Phase": phase}))
    with pytest.raises(ValueError, match=r"Phase: categories under no name, nor uncounted: \['G1'\]"):
        lv.check(adata, labels, paths[0], markers)
    phase["uncounted"] = ["G1"]
    adata.obs.loc[adata.obs_names[:3], "phase"] = None  # cells without a category have none
    paths, labels = _labels(adata, markers, write, l1(observations={"Phase": phase}))
    lv.check(adata, labels, paths[0], markers)
