"""The level files: read them, apply their splits and labels, check them against the data and the marker file.

A level is named after its file (``L2.yaml`` is level ``L2``). Every gene number is the share of a cluster's cells
with at least one count of the gene, in percent, rounded to a whole number.
"""

from collections.abc import Iterable, Sequence
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd

from cell_type_annotation import markers as mk
from cell_type_annotation.split import natural, split_by_expression, subcluster

UNCERTAIN = "_uncertain"
CLUSTER = "_cluster"
_TMP = "_cta_cluster"


def name(call: dict) -> str:
    """A call's label as it is written: the term, with the state in parentheses."""
    return f"{call['label']} ({call['state']})" if "state" in call else call["label"]


def term(label: str, markers: dict) -> str:
    """The marker-file term of a written label: without the state in parentheses that ``name`` appends."""
    head, _, tail = label.rpartition(" (")
    return head if head and tail.endswith(")") and tail[:-1] in markers.get("states", {}) else label


def _aligned(cluster: pd.Series, cells: pd.Index) -> np.ndarray:
    """``cluster`` in the order of ``cells``, matched by cell name, not by position."""
    aligned = cluster.reindex(cells)
    if aligned.isna().any():
        raise ValueError(f"{int(aligned.isna().sum())} cells have no cluster")
    return aligned.astype(str).to_numpy()


def _argument(call: dict) -> dict:
    """What a call says and why: the call without its clusters and their numbers."""

    def bare(value):
        if isinstance(value, dict):
            return {k: bare(v) for k, v in value.items()}
        return None if isinstance(value, list) and all(isinstance(v, int | float) for v in value) else value

    return bare({k: v for k, v in call.items() if k not in ("clusters", "cells")})


def read(path: str | Path, markers: dict) -> dict:
    """A level file, checked against its schema and, without the data, against the marker file.

    Raises
    ------
    ValueError
        Listing every label, state, term or observation that does not resolve, every gene that is no claim for the
        term it stands under, every alternative without markers, every list of numbers of the wrong length, and every
        call that differs from an earlier one in its clusters and numbers only.
    """
    import jsonschema

    content = mk.load_yaml(path)
    jsonschema.validate(content, mk.schema("level"))
    claimed = {(m["gene"], m["marks"]) for m in markers["markers"]}
    sets = content.get("gene_sets", {})
    observations = content.get("observations", {})
    errors, arguments = [], []
    for i, call in enumerate(content["calls"]):
        where = f"call {i + 1} ({name(call)}: {', '.join(call['clusters'])})"
        n = len(call["clusters"])
        if (argument := _argument(call)) in arguments:
            errors.append(f"{where}: same label and reason as call {arguments.index(argument) + 1}; make them one call")
        arguments.append(argument)
        if len(call["cells"]) != n:
            errors.append(f"{where}: {len(call['cells'])} numbers under cells")
        if call["label"] not in markers.get(content["terms"], {}):
            errors.append(f"{where}: {call['label']} is no term of the marker file's {content['terms']}")
        if "state" in call and call["state"] not in markers.get("states", {}):
            errors.append(f"{where}: {call['state']} is no term of the marker file's states")
        alternatives = call.get("alternatives", {})
        for block in ("markers", "lacks"):
            for t, by_gene in call.get(block, {}).items():
                if mk.section(markers, t) is None:
                    errors.append(f"{where}: {t} is no term of the marker file")
                    continue
                if block == "markers" and not (
                    mk.related(markers, t, call["label"]) or t == call.get("state") or t in alternatives
                ):
                    errors.append(f"{where}: {t} is neither related to the label, its state, nor under alternatives")
                for gene, numbers in by_gene.items():
                    if unclaimed := [g for g in sets.get(gene, [gene]) if (g, t) not in claimed]:
                        errors.append(f"{where}: {', '.join(unclaimed)} is no claim of the marker file for {t}")
                    if len(numbers) != n:
                        errors.append(f"{where}: {len(numbers)} numbers for {gene}")
        for t in alternatives:
            if t not in call.get("markers", {}):
                errors.append(f"{where}: alternative {t} has no markers")
            if t in mk.above(markers, call["label"]):
                errors.append(f"{where}: alternative {t} is the label or above it")
        for kind, cited in call.get("observed", {}).items():
            spec = observations.get(kind)
            if spec is None:
                errors.append(f"{where}: {kind} is no entry of observations")
            elif "counts" in spec and not isinstance(cited, dict) or "statistic" in spec and isinstance(cited, dict):
                errors.append(f"{where}: {kind} has the wrong form for its observation")
            elif isinstance(cited, dict):
                errors += [f"{where}: {kind} counts nothing for {k}" for k in cited if k not in spec["counts"]]
                errors += [f"{where}: {len(v)} numbers for {kind}, {k}" for k, v in cited.items() if len(v) != n]
            elif len(cited) != n:
                errors.append(f"{where}: {len(cited)} numbers for {kind}")
    errors += [
        f"show: {t} is no term of the marker file" for t in content.get("show", {}) if not mk.section(markers, t)
    ]
    if errors:
        raise ValueError(f"{path}: {len(errors)} problems:\n" + "\n".join(errors))
    return content


def apply(
    adata: ad.AnnData,
    cluster_key: str,
    paths: Sequence[str | Path],
    markers: dict,
    *,
    layer: str | None = None,
    counts_layer: str | None = None,
    stored: pd.Series | None = None,
) -> pd.DataFrame:
    """Apply level files in order: run each level's splits, then label every cluster.

    Leiden splits differ between CPU types: store the returned ``cluster`` once, and pass it as ``stored`` to every
    later run, which reads a split's parts from it instead of computing them (``split.subcluster``).

    A cluster no call of a level names keeps the label of the level it ``follows``, cell by cell, so the parts of a
    later split keep the labels of the levels before it. ``layer`` holds log-normalized expression for Leiden splits,
    ``counts_layer`` counts for splits along markers (both default ``X``). ``adata`` is left as it was.

    Returns
    -------
    One row per cell: its ``cluster`` after all splits, and per level its label, ``<level>_uncertain`` and
    ``<level>_cluster``, its cluster as that level saw it.

    Raises
    ------
    ValueError
        Where a split's parts differ from the data, a call names an unknown cluster, a cluster is in two calls, or a
        cluster of the first level, or of one without ``follows``, has no call.
    """
    adata.obs[_TMP] = adata.obs[cluster_key].astype(str)
    try:
        labels = pd.DataFrame(index=adata.obs_names)
        errors = []
        for path in paths:
            level, content = Path(path).stem, read(path, markers)
            for cluster, spec in content.get("splits", {}).items():
                min_cells = spec.get("min_cells")
                if "leiden" in spec:
                    subcluster(adata, _TMP, cluster, **spec["leiden"], min_cells=min_cells, stored=stored, layer=layer)
                else:
                    split_by_expression(
                        adata, _TMP, cluster, **spec["expression"], min_cells=min_cells, layer=counts_layer
                    )
                parts = adata.obs[_TMP].astype(str)
                sizes = parts[parts.str.startswith(cluster + ".")].value_counts().to_dict()
                if sizes != spec["parts"]:
                    errors.append(f"{level}: split of {cluster}: parts {dict(sorted(sizes.items()))}")
            cluster = adata.obs[_TMP].astype(str)
            label = pd.Series(pd.NA, index=adata.obs_names, dtype=object)
            uncertain = pd.Series(False, index=adata.obs_names)
            for i, call in enumerate(content["calls"]):
                for c in call["clusters"]:
                    cells = cluster == c
                    if not cells.any():
                        errors.append(f"{level}, call {i + 1}: no cluster {c}")
                    elif label[cells].notna().any():
                        errors.append(f"{level}: cluster {c} is in two calls")
                    label[cells] = name(call)
                    uncertain[cells] = "uncertain" in call
            followed = content.get("follows")
            unnamed = label.isna()
            if followed is not None:
                if followed not in labels:
                    errors.append(f"{level}: follows {followed}, which is no earlier level")
                else:
                    label[unnamed] = labels.loc[unnamed, followed]
                    uncertain[unnamed] = labels.loc[unnamed, followed + UNCERTAIN]
            elif unnamed.any():
                errors.append(f"{level}: clusters {sorted(set(cluster[unnamed]))} have no call")
            labels[level], labels[level + UNCERTAIN] = label, uncertain
            labels[level + CLUSTER] = cluster
        if errors:
            raise ValueError(f"{len(errors)} problems:\n" + "\n".join(errors))
        labels.insert(0, "cluster", adata.obs[_TMP].astype(str))
        return labels
    finally:
        del adata.obs[_TMP]


def _levels(labels: pd.DataFrame) -> list[str]:
    """The level columns of ``apply``'s output, in order."""
    return [c for c in labels.columns if c != "cluster" and not c.endswith((UNCERTAIN, CLUSTER))]


def _detected(adata: ad.AnnData, names: Iterable[str], layer: str | None, sets: dict | None = None) -> pd.DataFrame:
    """Per cell and gene, or gene set (any of its genes), whether the cell has at least one count."""
    sets = sets or {}
    names = list(dict.fromkeys(names))
    genes = list(dict.fromkeys(g for n in names for g in sets.get(n, [n])))
    sub = adata[:, genes]
    values = sub.X if layer is None else sub.layers[layer]
    values = values.toarray() if hasattr(values, "toarray") else np.asarray(values)
    has = pd.DataFrame(values > 0, index=adata.obs_names, columns=genes)
    return pd.DataFrame({n: has[sets[n]].any(axis=1) if n in sets else has[n] for n in names}, index=has.index)


def _shares(detected: pd.DataFrame, cluster: pd.Series, clusters: Sequence[str]) -> pd.DataFrame:
    """Per gene (rows) and cluster (columns), the cells with the gene, in percent, rounded."""
    means = detected.groupby(_aligned(cluster, detected.index)).mean() * 100
    return means.loc[list(clusters)].T.round().astype(int)


def _observed(adata: ad.AnnData, cluster: pd.Series, clusters: Sequence[str], spec: dict, key: str | None) -> list:
    values = adata.obs[spec["obs"]]
    groups = _aligned(cluster, adata.obs_names)
    if "counts" in spec:
        per = values.astype(str).isin(spec["counts"][key]).groupby(groups).mean() * 100
    else:
        per = values.groupby(groups).agg(spec["statistic"])
    return [round(float(per[c])) for c in clusters]


def _claim_columns(claims: list[dict]) -> dict:
    """The contexts and references of the claims behind a statement, for the statements table."""
    return {
        "claim_cell_types": "; ".join(sorted({", ".join(m.get("in_cell_types", [])) for m in claims})),
        "claim_structures": "; ".join(sorted({", ".join(m.get("in_structures", [])) for m in claims})),
        "refs": ", ".join(sorted({r for m in claims for r in m.get("refs", [])})),
        "proxy_for": ", ".join(sorted({m["proxy_for"] for m in claims if "proxy_for" in m})),
        "source": ", ".join(sorted({"local" if m.get("local") else "central" for m in claims})),
    }


def draft(
    adata: ad.AnnData,
    cluster: pd.Series,
    call: dict,
    *,
    observations: dict | None = None,
    gene_sets: dict | None = None,
    layer: str | None = None,
) -> dict:
    """A call with its numbers filled in from the data, for the level file.

    ``call`` is written without numbers: ``clusters``, ``label``, and the other fields as they go into the file,
    except that ``markers`` and ``lacks`` map each term to a list of genes, and ``observed`` is a list of names of
    ``observations`` (the level file's entries); for one with ``counts``, every name it counts is filled in.
    ``gene_sets`` are the level file's: a set's name stands where a gene would.
    ``cluster`` holds each cell's cluster: ``apply(...)["cluster"]``, or the clustering itself before a first level
    file exists. ``layer`` holds the expression whose zeros mean no count (default ``X``).
    """
    cluster, clusters = cluster.astype(str), call["clusters"]
    out = {"clusters": list(clusters), "cells": [int((cluster == c).sum()) for c in clusters]}
    out |= {k: v for k, v in call.items() if k not in out}
    blocks = [b for b in ("markers", "lacks") if b in call]
    genes = [g for b in blocks for gs in call[b].values() for g in gs]
    if genes:
        shares = _shares(_detected(adata, genes, layer, gene_sets), cluster, clusters)
        for b in blocks:
            out[b] = {t: {g: shares.loc[g].tolist() for g in gs} for t, gs in call[b].items()}
    if "observed" in call:
        out["observed"] = {}
        for kind in call["observed"]:
            spec = (observations or {})[kind]
            keys = spec["counts"] if "counts" in spec else [None]
            numbers = {k: _observed(adata, cluster, clusters, spec, k) for k in keys}
            out["observed"][kind] = numbers if "counts" in spec else numbers[None]
    return out


def check(
    adata: ad.AnnData, labels: pd.DataFrame, path: str | Path, markers: dict, *, layer: str | None = None
) -> pd.DataFrame:
    """Hold a level file against the data and the marker file.

    Checks the cells and every number against the data; what the evidence means is the reviewer's to judge, and a
    question mark the agent's, with one exception: a marker of the label, or of a term above it, used outside its
    claim's context needs ``out_of_scope`` under ``uncertain``. Where an observation lists ``uncounted``, every
    category of its column must be counted under a name or listed there. ``labels`` is the output of ``apply`` with
    this level among its columns; ``layer`` holds the expression whose zeros mean no count (default ``X``).

    Returns
    -------
    The statements table a reviewer reads: per call and cluster, every gene and observation the call states, with
    the claims behind a gene, whether they come from the central or a local marker file, and whether the cluster is
    within their scope; each departure the call records (``against``); and, as ``uncited``, the claims for the label
    the call does not name, with the share of cells that have the gene (empty where it is not measured).

    Raises
    ------
    ValueError
        Listing every mismatch.
    """
    level, content = Path(path).stem, read(path, markers)
    levels = _levels(labels)
    earlier = levels[: levels.index(level) + 1]
    cluster = labels[level + CLUSTER].astype(str)
    sizes = cluster.value_counts()
    per_cluster = labels[earlier].groupby(cluster.to_numpy()).first().map(lambda x: term(x, markers))
    observations = content.get("observations", {})
    sets = content.get("gene_sets", {})
    by_claim: dict[tuple[str, str], list[dict]] = {}
    for m in markers["markers"]:
        by_claim.setdefault((m["gene"], m["marks"]), []).append(m)
    calls = content["calls"]
    named = {g for call in calls for b in ("markers", "lacks") for gs in call.get(b, {}).values() for g in gs}
    uncited = {m["gene"] for call in calls for m in markers["markers"] if m["marks"] == call["label"]}
    measured = sorted(n for n in named | uncited if set(sets.get(n, [n])) <= set(adata.var_names))
    detected = _detected(adata, measured, layer, sets)
    errors, rows = [], []
    for kind, spec in observations.items():
        if "uncounted" in spec:  # counted in full: every category is under a name, or stands for none
            listed = {c for categories in spec["counts"].values() for c in categories} | set(spec["uncounted"])
            if left := sorted(set(adata.obs[spec["obs"]].dropna().astype(str)) - listed):
                errors.append(f"{level}: {kind}: categories under no name, nor uncounted: {left}")
    for i, call in enumerate(calls):
        clusters, label = call["clusters"], call["label"]
        where = f"{level}, call {i + 1} ({name(call)}: {', '.join(clusters)})"
        if missing := [c for c in clusters if c not in sizes]:
            errors.append(f"{where}: no clusters {missing}")
            continue
        if call["cells"] != (cells := [int(sizes[c]) for c in clusters]):
            errors.append(f"{where}: cells: {cells}")
        alternatives = call.get("alternatives", {})
        context = {
            c: {a for t in per_cluster.loc[c] for m in [t, *mk.members(markers, t)] for a in mk.above(markers, m)}
            for c in clusters
        }  # the cluster's labels so far, the members of a combined one, and the terms above them
        base = {"level": level, "call": i + 1, "label": name(call)}
        for block in ("markers", "lacks"):
            for t, by_gene in call.get(block, {}).items():
                supports = mk.related(markers, t, label)
                relation = (
                    "lacks" if block == "lacks"
                    else "the label" if t == label
                    else "above the label" if t in mk.above(markers, label)
                    else "a member of the label" if t in mk.members(markers, label)
                    else "below the label" if supports
                    else "the state" if t == call.get("state")
                    else f"alternative, {next(iter(alternatives[t])).replace('_', ' ')}"
                )  # fmt: skip
                genes = [g for g in by_gene if g in detected]
                if absent := [g for g in by_gene if g not in detected]:
                    errors.append(f"{where}: {absent} not in the data")
                shares = _shares(detected[genes], cluster, clusters) if genes else None
                for gene in genes:
                    actual = shares.loc[gene].tolist()
                    if list(by_gene[gene]) != actual:
                        errors.append(f"{where}: {gene}: {actual}")
                    members = sets.get(gene, [gene])
                    claims = [m for g in members for m in by_claim.get((g, t), [])]
                    for c, number in zip(clusters, actual, strict=True):
                        # a gene's claims are independent: the cluster needs to be within one of them;
                        # a set counts each of its genes, so every gene needs that
                        in_type = all(
                            any(
                                not m.get("in_cell_types") or context[c] & set(m["in_cell_types"])
                                for m in by_claim[g, t]
                            )
                            for g in members
                        )
                        in_place = all(
                            any(
                                not m.get("in_structures") or context[c] & set(m["in_structures"])
                                for m in by_claim[g, t]
                            )
                            for g in members
                        )
                        if (
                            block == "markers"
                            and relation in ("the label", "above the label", "a member of the label")
                            and not (in_type and in_place)
                            and "out_of_scope" not in call.get("uncertain", [])
                        ):
                            errors.append(
                                f"{where}: {gene} marks {t} in another context than cluster {c}'s; extend its claim"
                                " with a paper, or mark the call out_of_scope"
                            )
                        rows.append(
                            base | {
                                "cluster": c, "cells": int(sizes[c]), "statement": block, "term": t,
                                "relation": relation, "evidence": gene, "value": number,
                                "cell_type_in_scope": in_type, "structure_in_scope": in_place,
                            } | _claim_columns(claims)
                        )  # fmt: skip
        for kind, cited in call.get("observed", {}).items():
            spec = observations[kind]
            for key, numbers in cited.items() if isinstance(cited, dict) else [(None, cited)]:
                actual = _observed(adata, cluster, clusters, spec, key)
                if list(numbers) != actual:
                    errors.append(f"{where}: {kind}{f', {key}' if key else ''}: {actual}")
                rows += [
                    base | {
                        "cluster": c, "cells": int(sizes[c]), "statement": "observed", "term": key, "evidence": kind,
                        "value": v,
                    }
                    for c, v in zip(clusters, actual, strict=True)
                ]  # fmt: skip
        rows += [
            base | {"cluster": c, "cells": int(sizes[c]), "statement": "against", "evidence": a["evidence"],
                    "relation": f"{a['why']} ({a['by']}, {a['date']})"}
            for a in call.get("against", [])
            for c in clusters
        ]  # fmt: skip
        cited_genes = {g for n in call.get("markers", {}).get(label, {}) for g in sets.get(n, [n])}
        rest = sorted({m["gene"] for m in markers["markers"] if m["marks"] == label} - cited_genes)
        shares = _shares(detected[[g for g in rest if g in detected]], cluster, clusters) if rest else None
        for gene in rest:
            claims = by_claim[gene, label]
            for c in clusters:
                rows.append(
                    base | {
                        "cluster": c, "cells": int(sizes[c]), "statement": "uncited", "term": label,
                        "relation": "the label", "evidence": gene,
                        "value": shares.loc[gene, c] if gene in detected else None,
                    } | _claim_columns(claims)
                )  # fmt: skip
    if errors:
        raise ValueError(f"{path}: {len(errors)} mismatches:\n" + "\n".join(errors))
    return pd.DataFrame(rows)


def nesting(labels: pd.DataFrame, markers: dict) -> pd.DataFrame:
    """Clusters whose labels do not nest across levels; empty when all do.

    Two labels of one cluster from the same section of the marker file nest when one is the other or above it.
    Labels from different sections never conflict, and a pair where exactly one term ``crosses`` is exempt.
    ``labels`` is the output of ``apply``; states are ignored.
    """
    levels = _levels(labels)
    per_cluster = (
        labels[levels].groupby(labels["cluster"].astype(str).to_numpy()).first().map(lambda x: term(x, markers))
    )
    rows = []
    for c, row in per_cluster.iterrows():
        for i, a_level in enumerate(levels):
            for b_level in levels[i + 1 :]:
                a, b = row[a_level], row[b_level]
                where = mk.section(markers, a)
                if where is None or where != mk.section(markers, b) or mk.related(markers, a, b):
                    continue
                if markers[where][a].get("crosses", False) != markers[where][b].get("crosses", False):
                    continue
                rows.append({"cluster": c, "level": a_level, "label": a, "other_level": b_level, "other_label": b})
    return pd.DataFrame(rows, columns=["cluster", "level", "label", "other_level", "other_label"])


def hierarchy(labels: pd.DataFrame, markers: dict) -> str:
    """The annotation as a text tree, coarse to fine, with the cells and clusters under each label.

    A label that a level keeps from the level before is not repeated. Every pair of labels that does not nest
    (``nesting``) is marked on the line of the finer one.
    """
    levels = _levels(labels)
    cluster = labels["cluster"].astype(str)
    conflicts: dict[tuple[str, str], set[str]] = {}
    for r in nesting(labels, markers).itertuples():
        conflicts.setdefault((r.cluster, r.other_level), set()).add(f"not within {r.label} ({r.level})")
    lines = []

    def walk(cells: pd.Series, depth: int, indent: int) -> None:
        if depth == len(levels):
            return
        level = levels[depth]
        for label, n in labels.loc[cells, level].value_counts().items():
            part = cells & (labels[level] == label)
            if depth and labels.loc[part, levels[depth - 1]].eq(label).all():
                walk(part, depth + 1, indent)
                continue
            clusters = sorted(cluster[part].unique(), key=natural)
            flags = sorted({f for c in clusters for f in conflicts.get((c, level), ())})
            mark = f"  ✗ {'; '.join(flags)}" if flags else ""
            lines.append(f"{'  ' * indent}{level} {label}  [{n} cells; clusters {', '.join(clusters)}]{mark}")
            walk(part, depth + 1, indent + 1)

    walk(pd.Series(True, index=labels.index), 0, 0)
    return "\n".join(lines)
