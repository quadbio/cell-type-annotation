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

### Reference data

The best reference matches the query in species, tissue, stage and assay (cells or nuclei, whole transcriptome or
panel), and was annotated by people who know the tissue. Prefer, in this order: an integrated atlas of the organ,
often published with a model to map onto (scvi-hub, scArches), e.g. the lung (HLCA) or neural organoids (HNOCA); a
curated multi-organ atlas; a single study. Check the reference's labels on clusters the markers already place, and
record its version.

| resource | what it holds | use it for | caveats |
| --- | --- | --- | --- |
| [CELLxGENE Discover](https://cellxgene.cziscience.com/) and [Census](https://chanzuckerberg.github.io/cellxgene-census/) | hundreds of studies, mostly human and mouse, in one schema with ontology ids; Census queries them from Python | a reference of many studies; Tabula Sapiens, Tabula Muris Senis, the GTEx nuclei, HLCA and HNOCA are in it too | labels are each study's own, of mixed quality; cap and subsample cells, record the Census version; about a quarter of genes have no symbol |
| [Tabula Sapiens](https://tabula-sapiens.sf.czbiohub.org/) | human, 24 tissues in v1 (Science 2022), twice the cells and four more tissues in v2 (Cell 2026), many organs from the same donors | a multi-organ adult reference annotated by one consortium | adult donors only |
| [Tabula Muris Senis](https://tabula-muris-senis.sf.czbiohub.org/) | mouse, 23 tissues across the lifespan (Nature 2020) | a multi-organ mouse reference, age-matched | adult and ageing mice; no development |
| [HuBMAP Data Portal](https://portal.hubmapconsortium.org/) | sequencing and spatial datasets of healthy adult human organs | references, spatial ones included | check how each dataset was annotated |
| [HCA Data Portal](https://data.humancellatlas.org/) | community data of hundreds of projects, with standardised metadata; the HCA's integrated atlases | finding a study or atlas of the tissue | processed matrices and labels vary by project |
| [Allen Brain Cell Atlas](https://portal.brain-map.org/atlases-and-data/bkp/abc-atlas) | whole-brain data and taxonomies of mouse (Nature 2023) and human, with their marker genes | brain; MapMyCells maps a query onto them, a targeted panel included | brain only |
| [GTEx single-nucleus](https://gtexportal.org/home/singleCellOverviewPage) | nuclei of eight frozen human tissues, four protocols (Science 2022) | a reference for nuclei from archived tissue | eight tissues |
| [Single Cell Expression Atlas](https://www.ebi.ac.uk/gxa/sc/home) | EMBL-EBI's single-cell experiments in many species, with marker genes per cell type | species beyond human and mouse | labels follow each study |
| [Single Cell Portal](https://singlecell.broadinstitute.org/single_cell) | studies as their authors uploaded them: processed matrix, metadata, clusters | a study found nowhere else | downloads need a login and have a daily quota; formats vary |
| [TISCH2](http://tisch.compbio.cn/) | about 190 tumour datasets, human and mouse, 50 cancer types (NAR 2023) | tumour microenvironments | tumours only |
| [scvi-hub](https://huggingface.co/scvi-tools) | trained scvi-tools models with their atlases | mapping without training a model | use the model's genes and input layer |
| [CellTypist models](https://www.celltypist.org/models) | classifiers per tissue | a classifier matched in tissue and stage | list them without downloading (`celltypist.models.get_models_index`) |

Where the data of a paper is in none of these: GEO and SRA, ArrayExpress (BioStudies) and ENA hold processed matrices
and reads in any form, with labels often only in a supplement; EGA and dbGaP hold human data under controlled access,
which takes an application.

### Markers and vocabulary

- **[HuBMAP ASCT+B tables](https://humanatlas.io/asctb-tables)**: per human organ, its structures, their cell types
  and the biomarkers of each, with Uberon and CL ids and references: terms and papers to read for the marker file.
- **The knowledgebase MCP** ([BioContextAI](https://github.com/biocontext-ai/knowledgebase-mcp)): Cell Ontology and
  Uberon terms (ontology tools), PanglaoDB markers (broad, shallow, frozen about 2020: a coarse prior), the Human
  Protein Atlas (expression per cell type across tissues, to see how specific a gene is), Europe PMC full text, gene
  id conversion.
- **Literature:** the user's Zotero library first, then Europe PMC. CellMarker 2.0 is a broad table of markers with
  their PubMed ids, a place to find papers to read.

## Traps common to all of them

- **Gene ids:** a model or reference with Ensembl ids against a query with symbols, or the reverse, shares no genes and
  may still return confident labels. Check the overlap first.
- **Targeted panels:** a model for the whole transcriptome fills missing genes with zeros and still returns confident
  labels. On a panel, map to a reference in a shared space instead, and report the panel's coverage.
- **Scale:** each tool expects one input scale (counts, or log1p per 10,000); check it before running.
- **Confidence** means something different for every method: compare it within a method, never across.
