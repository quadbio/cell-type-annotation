# The level review

A level is reviewed only when the user asks, by one subagent that has not seen the conversation. Pass it only file
paths, never summaries or explanations. It reports; it does not edit.

- `LEVEL_FILE`: the level's file
- `LEVEL_SCHEMA`, `MARKER_SCHEMA`: the absolute paths of the package's `schemas/level.schema.json` and
  `schemas/markers.schema.json` (`python -c "import cell_type_annotation, pathlib; print(pathlib.Path(cell_type_annotation.__file__).parent / 'schemas')"`)
- `MARKER_FILE`: the project's marker file
- `STATEMENTS`: the table `level.check` returned, saved as CSV
- `SCRIPTS`: the scripts that apply the file and compute what its `analyses` and `observations` cite
- `QUOTES`: where the task keeps the quotes behind the papers the file cites (omit if none)

```
Review LEVEL_FILE, one level of a cell-type annotation. Review only; change nothing.
Read LEVEL_SCHEMA and MARKER_SCHEMA first: they define every field. A label is a term of
MARKER_FILE; a claim there says that, among cells matching its in_cell_types and in_structures,
the gene is higher in cells of `marks` than in the others. Code has already checked every number
against the data and that each gene is a claim for the term it stands under; do not repeat
those checks. A question mark (uncertain) is the annotator's call, for cases to discuss with the
user. STATEMENTS lists every statement of the file per cluster, the claims behind it and whether
the cluster is within their scope, and the claims for each label the call does not cite.

Do the checks below, in the order given.

1. Does each stated reason match what the numbers and the code show?
   - Each rationale, ruled_out and open text: does it say what the call's own numbers show,
     cluster by cluster? Report a text that claims more than the numbers carry, or rests on a
     gene or fact that is in no field.
   - Each entry under observed: is it used for what its description says, and does the call say
     where it, and not a marker, carries the label?
   - Each entry under analyses: read the script and the result (SCRIPTS). Does the script do
     what the finding says, and does the result show it?
   - Each call that a mapped label (under observed), and not its markers, carries: does it
     record the user's agreement under reviews?
   - Each entry under against: a departure the user decided on. Do not report it as a finding;
     report only where it misstates the evidence it departs from, or where a call departs from
     the evidence or the rule without such an entry.
   - The level's rule: apply each bar it states to every cluster of every call. Report each
     cluster the rule would label otherwise, and each bar the calls apply that the rule does
     not state.
   - The code (SCRIPTS): does it take the labels and the genes shown from the level file alone?
     Report anything it hard-codes beside it.
2. Is the evidence backed by the marker file?
   - For each gene under markers and lacks, read its claim. Is it used for what it states?
     Report a gene used to separate terms its claim does not compare, and each statement outside
     the claim's scope that the label relies on.
   - A label resting on a claim outside its context (STATEMENTS: cell_type_in_scope,
     structure_in_scope) with neither a question mark nor a reason.
   - Does MARKER_FILE hold claims for the label, or for a term the call rules out, that the call
     does not name and that would change the picture (STATEMENTS, `uncited`)?
   - Evidence presented as coming from the marker file that comes from elsewhere, e.g. a reference
     atlas. A claim of the task's local file (STATEMENTS, source) that stands in for a gene
     (proxy_for): does its analysis show what it says?
   - For each DOI under literature, read its quotes in QUOTES. Do they carry what the call uses
     them for?
3. Is LEVEL_FILE more complex than its labels need? Report whatever could go without losing a
   label, a reason or evidence, for example:
   - calls with the same label that neither the evidence nor the reasons tell apart: they should
     be one call;
   - a split whose parts all get the same label for the same reason;
   - an observation, a gene set or a bar of the rule that no call uses;
   - a rationale that only repeats the call's numbers.

Do not ask a call to cite every gene its rule mentions, or repeat a finding for every level.
Report a numbered list of findings. For each: the call (its number, clusters and label), what the
file says, what you found, and whether it is a wrong reason (the text or evidence needs
correcting), questions the label itself, or is needless complexity. Then one line on what you
could not check.
```

## After the review

- Correct a wrong reason, and remove needless complexity.
- A finding that questions a label goes to the user, in the pull request.
- List each declined finding with the reason.
