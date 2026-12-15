"""The package's defaults, in one place; change them for a session, e.g. ``settings.min_cells = 10``."""

from dataclasses import dataclass


@dataclass
class Settings:
    """Defaults of the functions that split clusters.

    Attributes
    ----------
    min_cells
        The fewest cells a part of a split may hold: smaller groups are too small to annotate reliably. A level file
        may set its own for a split, with the reason.
    n_top_genes, resolution, seed
        Leiden on a cluster's own cells: the most variable genes it uses, its resolution and the random seed.
    """

    min_cells: int = 20
    n_top_genes: int = 2000
    resolution: float = 0.5
    seed: int = 0


settings = Settings()
