# The marker file

One per project: the vocabulary of every annotation in it and the genes its labels rest on. Format:
`cell_type_annotation/schemas/markers.schema.json` (a first line
`# yaml-language-server: $schema=https://raw.githubusercontent.com/quadbio/cell-type-annotation/main/src/cell_type_annotation/schemas/markers.schema.json`
lets editors check it); example: `examples/markers.yaml`. Name it in the project's `AGENTS.md` or `CLAUDE.md`.

## What goes in

- **`scope`**: species, system, stage and technology the claims were read for.
- **Terms** in up to three trees: `cell_types` (Cell Ontology, `is_a`), `structures` (Uberon, `part_of`) and `states`
  (cycling, stressed, low quality; GO or PATO). Ids from the knowledgebase MCP's ontology tools, `null` where none
  fits. `crosses: true` marks a term that runs across the others of its tree, such as the roof plate along every
  region of the neural tube; `any_of` makes a combined term, such as Midbrain/Hindbrain, for cells clearly of one of
  several terms.
- **`definition`**, once an annotation needs one: what a cell must show to get the label.
- **Claims** (`markers`): the gene is higher in `marks` than in the other cells, among the `in_cell_types` and
  `in_structures` given; a gene that marks several terms has a claim for each.
- **`references`**, cited by key from claims and definitions.

## Evidence

A claim rests on a sentence of a paper that was read; atlas expression alone does not count. Keep each quote, for
and against, with the task that added the claim: gene, term, supports or not, species and system, the quote, where it
stands. A language model's answer is a lead; look in the user's Zotero first, then Europe PMC, and report a paper that
cannot be read at once, with its DOI.

## A task's local file

A task that needs more, or less, keeps `results/annotation/markers.yaml`, points its level files at it, and holds
only the differences:

```yaml
extends: resources/markers.yaml      # the project's file, from the repository root
scope: a 500-gene imaging panel
markers:
  - gene: GENE1
    marks: Hindbrain
    proxy_for: HOXB2                 # not on the panel
    analysis: {script: scripts/proxies.py, result: results/proxies.csv, finding: GENE1 follows HOXB2 across regions}
excludes:
  - {gene: PAX6, marks: Diencephalon, why: its probe detects nothing in this run}
```

It extends the project's file only and repeats nothing of it; reading fails otherwise. What proves useful beyond the
task is proposed for the project's file.

## Changing it

New evidence is a proposed change, with its quote: made once the user agrees, or by whoever owns the file. When
papers disagree, the user decides and both sides' quotes are kept.

Quotes behind `examples/markers.yaml`, from Zheng et al., Nat Commun 2017 (10.1038/ncomms14049): "enrichment of
CD3D, part of the T-cell receptor complex"; "enrichment of NKG7 (ref. 18) in cluster 5"; "enrichment of CD79A (ref.
19) in cluster 7"; "enrichment of S100A8 and S100A9"; "dendritic cells (characterized by the presence of FCER1A)";
"CD16+ monocytes and CD16−/low monocytes"; "clusters 1, 4 and 6 are CD8+ cytotoxic T cells, whereas clusters 2 and 3
are CD4+ T cells"; "Cluster 7 was assigned as 'Monocytes' because of the expression of CD14 and FCN1"; "Cluster 8
showed preferential expression of megakaryocyte markers, such as PF4".
