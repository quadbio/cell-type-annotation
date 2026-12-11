from pathlib import Path

from cell_type_annotation import level as lv
from cell_type_annotation import markers as mk

EXAMPLES = Path(__file__).parents[1] / "skills" / "cell-type-annotation" / "examples"


def test_examples_valid():
    """The skill's example files follow the schemas; their numbers are checked on PBMC 3k by hand (README)."""
    markers = mk.read(EXAMPLES / "markers.yaml")
    for name in ("L1", "L2"):
        content = lv.read(EXAMPLES / f"{name}.yaml", markers)
        assert Path(content["vocabulary"]).name == "markers.yaml"
