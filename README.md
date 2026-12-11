# cell-type-annotation

A Claude Code plugin for hierarchical annotation of single-cell and spatial transcriptomics clusters, against a
defined vocabulary: marker genes first, with external evidence such as reference mapping or classifiers optional.
Every label states the evidence it rests on.

| Part | What it does |
| --- | --- |
| `skills/cell-type-annotation/` | the guidance: principles, the per-level workflow, the level review, and an overview of annotation approaches, packages and resources with their caveats |
| a project marker file | the vocabulary and the marker genes of each term, each resting on a paper |
| one annotation file per level | each call: clusters, label, and the evidence for and against it |
| `src/cell_type_annotation/` | a small Python package: the formats of both files, and checks of them against each other and the data |

An example of both files on PBMC 3k is in `skills/cell-type-annotation/examples/`.

## Use

Ask Claude to annotate a dataset's clusters: "what are these clusters?", "annotate the leiden clusters". It works with
the [analysis-workflow](https://github.com/quadbio/analysis-workflow) plugin, which decides where tasks, deliverables
and write-back go, and [sci-figures](https://github.com/quadbio/sci-figures) for figures. Both are recommended, neither
is required. The [knowledgebase MCP](https://github.com/biocontext-ai/knowledgebase-mcp) and a Zotero MCP help with
ontology terms and papers.

## Install

The plugin, from the [quadbio marketplace](https://github.com/quadbio/claude-plugins):

```
/plugin install cell-type-annotation --marketplace quadbio/claude-plugins
```

The package, where the annotation's scripts run, e.g. in a `pixi.toml`:

```toml
[pypi-dependencies]
cell-type-annotation = ">=1.0"
```

Version 0.4.3 was the last with the routing, report and hierarchy-figure machinery.

## Develop

```bash
uv sync --group dev
uv run pytest
uv run pre-commit run --all-files
claude plugin validate .
claude --plugin-dir .        # try the skill from this checkout
```

The example level files hold numbers of PBMC 3k (`scanpy.datasets.pbmc3k_processed()`, its `raw` with the codes of
`louvain` as clusters). The tests check their format; after changing them, apply and check them on the data:

```python
import scanpy as sc
from cell_type_annotation import level, markers

a = sc.datasets.pbmc3k_processed()
r = a.raw.to_adata()
r.obs["cluster"] = a.obs["louvain"].cat.codes.astype(str)
ex = "skills/cell-type-annotation/examples/"
vocab = markers.read(ex + "markers.yaml")
paths = [ex + "L1.yaml", ex + "L2.yaml"]
labels = level.apply(r, "cluster", paths, vocab)
for p in paths:
    level.check(r, labels, p, vocab)
```

## Release

Bump `version` in `.claude-plugin/plugin.json` and merge: the marketplace follows `main`, and users update when the
version changes. On that merge, `release.yaml` publishes the package to PyPI as `cell-type-annotation`, then tags
`v<version>` and creates a GitHub Release.

## License

MIT
