"""Read and check marker files and level files of a cluster annotation; split clusters. Defaults: ``settings``."""

from importlib.metadata import PackageNotFoundError, version

from cell_type_annotation import level, markers, split
from cell_type_annotation._settings import settings

try:
    __version__ = version("cell-type-annotation")
except PackageNotFoundError:  # pragma: no cover
    __version__ = "unknown"

__all__ = ["level", "markers", "settings", "split"]
