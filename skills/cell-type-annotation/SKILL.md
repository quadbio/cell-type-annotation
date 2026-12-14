---
name: cell-type-annotation
description: >-
  Cell-type annotation of clustered single-cell or spatial transcriptomics data (AnnData), level by level, the way a
  person does it: marker genes of a project marker file first, differential expression where they do not decide,
  external references as leads. Use whenever the user wants to annotate, label or identify the cell types or states
  of clusters, build or refine a label hierarchy, or create or extend a marker-gene file; even if they just say
  "what are these clusters?" or "label these cells".
---

# Cell-type annotation

You annotate clusters as a person would, following the
[annotation chapter of single-cell best practices](https://www.sc-best-practices.org/cellular-structure/annotation/):
first the marker genes of each cluster; where these do not give the answer, differential expression, going over the
genes that come out. Every label rests on evidence a reader can check, and the files below record it.

Paths starting with `references/` or `examples/` are in this skill's folder; all others are in the repository you
work in. The `cell_type_annotation` package reads and checks the files and splits clusters; everything else you write
yourself, with scanpy and the tools of `references/approaches.md`, since every annotation is different.

**Elsewhere.** Where tasks, scripts, deliverables, pull requests and write-back go is the repository's convention,
such as the analysis-workflow plugin; how figures look is the sci-figures plugin's; compute and jobs are the
environment's. This skill works without them; recommend installing them if missing.

## Files

| file | holds |
| --- | --- |
| the project's marker file | its vocabulary (cell types, structures, states) and claims: genes that mark a term, in a context, each resting on a paper. One per project; its schema: `cell_type_annotation/schemas/markers.schema.json`. How to build and extend it: `references/marker_file.md` |
| `results/annotation/markers.yaml` in the task, where needed | the task's local marker file: it `extends` the project's and holds only what this task adds (terms, claims for genes of a targeted panel) or `excludes`, each with its reason. Never a copy |
| `results/annotation/hierarchy.md` in the task | the labels of all levels so far as a tree, with cells and clusters, and every pair of labels that does not nest marked; written again after each level |
| `results/annotation/<level>.yaml` in the task | one file per level: its splits, its calls (clusters, label, the genes and other evidence they rest on, the alternatives and why not), and the reasons for any question mark. The single source of the level's labels; schema: `cell_type_annotation/schemas/level.schema.json` |

Read the schemas' descriptions: they define each field. A complete example on PBMC 3k: `examples/`.

```python
from cell_type_annotation import level, markers, split

vocab = markers.read("resources/markers.yaml")                    # schema and references checked
markers.claims(vocab, term="T cell")                             # the claims for a term, with context and refs
call = level.draft(adata, adata.obs["leiden"], {"clusters": ["0", "3"], "label": "T cell",
                   "markers": {"T cell": ["CD3D"]}})             # fills in cells and the numbers, for the file
labels = level.apply(adata, "leiden", paths, vocab)              # splits and labels of all levels so far, per cell
statements = level.check(adata, labels, paths[-1], vocab)        # fails on any mismatch; the table for the review
print(level.hierarchy(labels, vocab))                            # the tree across levels, conflicts of nesting marked
```

Every number in a level file is the share of a cluster's cells with at least one count of the gene, in percent,
rounded; `check` recomputes it, so a file cannot go stale.

## Principles

- **One level at a time**, coarse to fine; one deliverable and one pull request per level. A finer level may correct
  a coarser one: update the coarser level's file. Labels are written back to the shared object
  once, after the last level is settled.
- **A label is a term of the marker file**, with a state in parentheses where the state defines the cluster. A level's
  label names what the level adds; a cell's identity is the combination across levels. Where uncertain, the coarser
  term, or a combined term: cells clearly of the midbrain or the hindbrain, but not of the forebrain, are
  Midbrain/Hindbrain, a term with `any_of: [Midbrain, Hindbrain]` in the project's or the task's marker file.
- **The project's marker file is used flexibly, and explicitly.** A task adds or excludes what it needs in its local
  marker file, with a reason; it never copies the project's file.
- **A claim holds only in its context**, the cell types and structures it lists. Where a cluster carries a marker whose
  claim holds in another context: check the cluster's earlier labels, which may be wrong; look for a paper that
  extends the claim, and extend the file; failing both, make the call with a question mark (`out_of_scope`), without
  which `check` fails where the claim is for the label or a term above it. A cluster left at a
  coarser label never reaches claims scoped to a finer term: the level's rule says what places it there, e.g. the
  genes of a child term in a third or more of its cells.
- **A question mark** marks a call you judge uncertain and want to discuss with the user: weak markers of the label, a
  claim used out of its context, or an open alternative; never the size of a cluster alone. It is your judgement;
  only a marker of the label used out of its context sets it.
- **External evidence is a lead**, confirmed or rejected with the marker genes of the data. Where the markers decide, a
  mapped label is a lead; where they do not, it is evidence, cited in the level file like a gene, and carries the call
  only with the user's agreement under the call's `reviews`. It never overrides the markers. A reference often lacks
  the finest terms, and its nearest category then misleads. Before using a yardstick derived from a reference, test
  it on clusters the markers already place.
- **Say where each piece of evidence comes from**: the marker file, a paper, a reference atlas, an analysis of this data.
- **The condition is never evidence.** Once a level is done, its split by condition may be looked at as validation.
- **An answer about a gene from a language model is a lead.** It enters the files only once a paper is read and quoted.
  Report a paper that cannot be read to the user at once, with its DOI.
- **Targeted panels:** a gene not on the panel is unmeasured, never absent. Where the marker file's genes are missing,
  look for a measured gene that follows them in a suitable reference, and add it to the task's local marker file as
  `proxy_for` the missing gene, with that analysis; or state that the term cannot be called.
- **Bring the user decisions one at a time**, the ones that close a level. When evidence conflicts, as it often does in
  biology, the user decides.
- **A decision may go partly against the recorded evidence.** Never make the evidence fit the decision: keep the
  evidence as it is and record the departure under the call's `against`, with what speaks against it, why it was
  decided so, by whom and when. The same holds for a call that departs from the level's rule.

## Start

1. **Collect what you need**, from the context or the user: the biological system and its state; the technology
   (sequencing or imaging, a targeted or unbiased panel); the developmental timing where relevant; perturbations; the
   clustering to start from; the levels the user wants (what each adds, e.g. cell type, then region); the vocabulary,
   and the model of the system it follows, which decides the terms on each axis (e.g. the columnar or the prosomeric
   model of the brain). Settle the model before the first call.
2. **The marker file:** find the project's (its `AGENTS.md` or `CLAUDE.md` may name it). If there is none, suggest
   creating one (`references/marker_file.md`), seeded with the terms of the first level.
3. **External sources:** go over `references/approaches.md` for the system at hand and decide with the user which one
   or two to use, e.g. a closely related atlas to map to. Mapped labels become columns of `obs`.

## Each level

1. **Markers:** for each cluster, the claims of the marker file in its context (its labels from coarser levels), and
   the share of its cells with each gene, for every term the level could call, not only the likely one.
2. **Differential expression** (scanpy, Wilcoxon) for clusters the markers leave ambiguous; go over the genes that come
   out. A gene the data suggest and no paper backs is reported, not used.
3. **Split** a cluster that holds mixed identities, i.e. markers of two labels each in a part of its cells, and only
   where the parts differ in the genes of this level; clusters keep their ids, parts get a suffix:
   Leiden on its own cells (all variable genes, or genes informative for the split), or along the expression of one or
   more markers. A part smaller than `settings.min_cells` fails: split coarser, or set `min_cells` for the split with
   its reason. Leiden's parts differ between CPU types: store each cell's `cluster` from `apply` once, in the task's
   outputs, and pass it as `stored` from then on. Record the split, with its reason, in the level file; the parts keep
   the labels of earlier levels.
4. **Write the level file:** a call per set of clusters with one label and one reason; `draft` fills in the numbers.
   Give the level's `rule` in words, every bar with its number, "few" included; terms that share most of their genes
   need a stricter bar to be told apart. A term the level tests but does not call gets a sentence in the rule with
   its highest share across the clusters. Genes the rule counts together ("either gene") are a set under
   `gene_sets`. Then `apply` and `check`, which fails on any number that differs from the data,
   and write `hierarchy` to `results/annotation/hierarchy.md`, in a code block; resolve each line marked ✗ with the
   user, at this level or a coarser one.
5. **The marker file:** new evidence, a paper read and quoted, is a proposed change to the file; make it with the
   user's agreement, or ask whoever owns the file.
6. **The deliverable**, as the user defined it for the level, e.g. a figure of the labels and the evidence per
   cluster. It shows the genes of every term the level tested, called or not, each term its own group (`show`), in
   the colours of `colors`; a term keeps its colour across levels. The groups and their headers come from `show`,
   never from a list kept in the figure script; a group that carries no label has one colour, the same in every
   figure. Every number in a figure or its legend comes from the statements table or the level file, never typed by
   hand. Abbreviations read "Term (Abbr)" and are introduced in the figure; grey is only for cells outside the level's
   axis.
7. **Review** only when the user asks for it (`references/review.md`); offer it once the level is written. Then the
   pull request, and the user's sign-off, recorded under `signed_off`.

## Finish

After the last level, the hierarchy holds no line marked ✗. A term that runs across the others of its tree, such as
the roof plate along every region of the neural tube, carries `crosses: true` in the marker file. Then write the
labels back, once.
