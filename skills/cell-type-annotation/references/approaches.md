# Approaches, packages and resources

The marker genes of the data decide; everything here produces leads, and at most evidence where the markers do not
decide. Pick the one or two sources closest to the question with the user (a closely related atlas beats a generic
one), and read each tool's documentation before using it.

## Strategies

| strategy | what it gives | where it applies | caveats |
| --- | --- | --- | --- |
| Marker genes | the label, from the project's marker file | always first | claims hold in their context only; dropout makes a missing gene weak evidence at low counts |
| Differential expression | genes that separate a cluster from its neighbours, to read against the literature | clusters the markers leave ambiguous | compare within one cell type after the first level; a gene no paper backs is reported, not used |
| Mapping to a reference | labels transferred from an annotated atlas, per cell | a reference of the same system, stage and species exists | inherits the reference's labels and their quality; check its labels on clusters the markers already place |
| Classifiers | a label per cell from a pre-trained model | a model matched in tissue **and** stage | a mismatched model collapses onto a few types |
| Foundation models | a label per cell, zero-shot | broad human tissues | an extra opinion, never a primary annotator |

## Packages

- **[CellMapper](https://cellmapper.readthedocs.io/)**: k-NN mapping of labels between datasets in a shared latent
  space (a joint PCA, a CCA across modalities, or an integration model's embedding), with a confidence per cell.
  Align gene ids first, and normalize both datasets the same way.
- **[scvi-tools](https://scvi-tools.org/)**: scVI and scANVI for a shared latent space, and scArches-style mapping of a
  query onto a trained reference model; pre-trained models on [scvi-hub](https://huggingface.co/scvi-tools). Raw
  counts in the layer the model was trained on; seed every run.
- **[scVIVA-tools](https://github.com/YosefLab/scviva-tools)**: variational-inference models for spatial
  transcriptomics, e.g. to integrate an imaging panel with a dissociated reference before mapping.
- **[CellTypist](https://www.celltypist.org/)**: logistic-regression models per tissue. Input is log1p of counts
  normalized to 10,000 per cell; summarize its raw per-cell predictions, not the majority vote, which is one label per
  cluster by construction. `extract_top_markers` gives a model's markers without predicting.
- **[SCimilarity](https://genentech.github.io/scimilarity/)**: a human-only foundation model with a fixed gene order;
  heavy (tens of GB of memory and data).
- **Pan-human Azimuth** (`panhumanpy`): human, normal adult tissue only; it cannot be restricted to one tissue, so a
  label from another organ can win. Input is raw counts or exact log1p of counts per 10,000; symbols as `var_names`.

## Resources

- **[CELLxGENE Census](https://chanzuckerberg.github.io/cellxgene-census/)**: millions of annotated cells to build a
  reference from. Labels are the authors' own and of mixed quality. Cap and subsample the cells, record the Census
  version, and expect about a quarter of genes without a symbol.
- **[scvi-hub](https://huggingface.co/scvi-tools)**: trained reference models with their atlases.
- **[CellTypist models](https://www.celltypist.org/models)**: list them without downloading
  (`celltypist.models.get_models_index`).
- **The knowledgebase MCP** ([BioContextAI](https://github.com/biocontext-ai/knowledgebase-mcp)): Cell Ontology and
  Uberon terms (ontology tools), PanglaoDB markers (broad, shallow, frozen about 2020: a coarse prior), Human Protein
  Atlas, Europe PMC full text, gene id conversion.
- **[HuBMAP Data Portal](https://portal.hubmapconsortium.org/)**: sequencing and spatial datasets of healthy adult
  human organs, to build a reference from; check how each was annotated. Its
  [ASCT+B tables](https://humanatlas.io/asctb-tables) list each organ's structures, cell types and their biomarkers,
  with ontology ids and references: a source of vocabulary and of papers to read for claims.
- **[Allen Brain Cell Atlas](https://portal.brain-map.org/atlases-and-data/bkp/abc-atlas)**: the data and taxonomies
  of whole mouse and human brain, with their marker genes; brain only. MapMyCells maps a query onto them, a targeted
  panel included.
- **Literature:** the user's Zotero library first, then Europe PMC. CellMarker 2.0 is a broad table of markers with
  their PubMed ids, a place to find papers to read.

## Traps common to all of them

- **Gene ids:** a model or reference with Ensembl ids against a query with symbols, or the reverse, shares no genes and
  may still return confident labels. Check the overlap first.
- **Targeted panels:** a model for the whole transcriptome fills missing genes with zeros and still returns confident
  labels. On a panel, map to a reference in a shared space instead, and report the panel's coverage.
- **Scale:** each tool expects one input scale (counts, or log1p per 10,000); check it before running.
- **Confidence** means something different for every method: compare it within a method, never across.
