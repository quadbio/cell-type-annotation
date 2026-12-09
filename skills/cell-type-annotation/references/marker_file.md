# The marker file

One file per project, the source of truth for the vocabulary of every annotation in it and for the genes the labels
rest on. Its format is `cell_type_annotation/schemas/markers.schema.json`; `examples/markers.yaml` is a small one.
Point editors at the schema with a first line
`# yaml-language-server: $schema=https://raw.githubusercontent.com/quadbio/cell-type-annotation/main/src/cell_type_annotation/schemas/markers.schema.json`,
and name the file in the project's `AGENTS.md` or `CLAUDE.md`.

## What goes in

- **`scope`**: species, system, stage and technology the claims were read for.
- **Terms**, in up to three trees: `cell_types` (what a cell is; Cell Ontology ids, parent `is_a`), `structures`
  (where it comes from; Uberon ids, parent `part_of`) and `states` (what it is doing: cycling, stressed, low quality;
  GO or PATO ids where they fit). Look ids up with the knowledgebase MCP's ontology tools; `null` where the ontology
  has no term. A term that combines with any other of its tree, such as a dorso-ventral plate with any region of the
  neural tube, carries `crosses: true`.
- **`definition`**, for a term once an annotation needs one: what a cell must show to get the label, in any assay.
- **Claims** (`markers`): the gene is higher in cells of `marks` than in the others, among cells of the
  `in_cell_types` and `in_structures` given. A claim that holds only within a context says so; a gene that marks
  several terms has a claim for each.
- **`references`**: every claim and definition cites papers by key.

## Evidence

- A claim rests on a paper that was read: a sentence of it states the claim. Atlas expression alone does not count,
  and a gene without clear evidence is left out.
- Keep the quote: one row per quote, with the gene, the term the sentence is about, whether it supports or speaks
  against the claim, the species and system, the verbatim quote, and where in the paper it stands. Keep it with the
  task that added the claim; keep the quotes against a claim too, a reviewer needs them most.
- An answer about a gene from a language model is a lead, never a reference. Look in the user's Zotero library first,
  then Europe PMC. Report a paper that matters and cannot be read to the user at once, with its DOI.

## Changing it

An annotation may deviate from the file, with a reason, and usually with a change to it: a claim added or put in its
context, a term or definition added. Propose the change with its quote; make it once the user agrees, or ask whoever
owns the file. When papers disagree, the user decides, and the quotes on both sides are kept.

Example quotes behind `examples/markers.yaml`, from Zheng et al., Nat Commun 2017 (10.1038/ncomms14049):
"enrichment of CD3D, part of the T-cell receptor complex"; "enrichment of NKG7 (ref. 18) in cluster 5"; "enrichment
of CD79A (ref. 19) in cluster 7"; "enrichment of S100A8 and S100A9"; "dendritic cells (characterized by the presence of
FCER1A)"; "CD16+ monocytes and CD16−/low monocytes"; "clusters 1, 4 and 6 are CD8+ cytotoxic T cells, whereas clusters
2 and 3 are CD4+ T cells"; "Cluster 7 was assigned as 'Monocytes' because of the expression of CD14 and FCN1";
"Cluster 8 showed preferential expression of megakaryocyte markers, such as PF4".
