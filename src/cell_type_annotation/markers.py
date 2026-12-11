"""The marker file: read and check it, walk its term trees, list its claims."""

import json
from importlib.resources import files
from pathlib import Path

import pandas as pd
import yaml

SECTIONS = ("cell_types", "structures", "states")
PARENT = {"cell_types": "is_a", "structures": "part_of", "states": "is_a"}


class _Loader(yaml.SafeLoader):
    """YAML without implicit dates: a date stays the string the schemas expect."""


_Loader.yaml_implicit_resolvers = {
    key: [(tag, regexp) for tag, regexp in resolvers if tag != "tag:yaml.org,2002:timestamp"]
    for key, resolvers in yaml.SafeLoader.yaml_implicit_resolvers.items()
}


def load_yaml(path: str | Path) -> dict:
    """A YAML file, dates kept as strings."""
    return yaml.load(Path(path).read_text(), Loader=_Loader)  # noqa: S506 (a SafeLoader)


def schema(name: str) -> dict:
    """One of the package's JSON schemas: ``"markers"`` or ``"level"``."""
    return json.loads(files("cell_type_annotation").joinpath("schemas", f"{name}.schema.json").read_text())


def repository_root(path: str | Path) -> Path:
    """The repository that holds ``path``: the nearest parent with a ``.git``."""
    path = Path(path).resolve()
    for parent in (path, *path.parents):
        if (parent / ".git").exists():
            return parent
    raise ValueError(f"{path} is in no git repository")


def read(path: str | Path) -> dict:
    """A marker file, checked against its schema and for what the schema cannot express.

    A local file (``extends``) is merged into the central file it names, a path from the repository root: its terms,
    claims and references are added, and the central claims it ``excludes`` are removed. A local claim carries
    ``"local": True``.

    Raises
    ------
    ValueError
        Listing every term, parent or reference that does not resolve, every cycle and every duplicate claim; for a
        local file also every term or reference it repeats from the central file and every exclusion that matches no
        central claim.
    """
    import jsonschema

    content = load_yaml(path)
    jsonschema.validate(content, schema("markers"))
    errors = []
    if "extends" in content:
        central_path = Path(content["extends"])
        if not central_path.is_absolute():
            central_path = repository_root(path) / central_path
        central = load_yaml(central_path)
        jsonschema.validate(central, schema("markers"))
        if "extends" in central:
            raise ValueError(f"{path}: {central_path} extends another file; a local file extends the central file")
        content = _merge(central, content, errors)
    errors += _problems(content)
    if errors:
        raise ValueError(f"{path}: {len(errors)} problems:\n" + "\n".join(errors))
    return content


def _merge(central: dict, local: dict, errors: list[str]) -> dict:
    """The central file with a local file's additions and exclusions; conflicts go to ``errors``."""
    merged = {"scope": local["scope"], "central_scope": central["scope"], "extends": local["extends"]}
    for key in (*SECTIONS, "references"):
        repeated = sorted(set(central.get(key, {})) & set(local.get(key, {})))
        errors += [f"{key} {name}: in the central file already" for name in repeated]
        merged[key] = central.get(key, {}) | local.get(key, {})
    excluded = {(e["gene"], e["marks"]) for e in local.get("excludes", [])}
    central_claims = {(c["gene"], c["marks"]) for c in central["markers"]}
    errors += [f"excludes {g} marks {t}: no claim of the central file" for g, t in sorted(excluded - central_claims)]
    merged["markers"] = [c for c in central["markers"] if (c["gene"], c["marks"]) not in excluded]
    merged["markers"] += [claim | {"local": True} for claim in local.get("markers", [])]
    merged["excludes"] = local.get("excludes", [])
    return merged


def _problems(content: dict) -> list[str]:
    """What the schema cannot check: names that do not resolve, cycles, duplicate claims."""
    errors = []
    references = content.get("references", {})
    sections = {s: content.get(s, {}) for s in SECTIONS}
    seen: dict[str, str] = {}
    for section, terms in sections.items():
        for term, entry in terms.items():
            if term in seen:
                errors.append(f"{term} is in both {seen[term]} and {section}")
            seen[term] = section
            if "part_of" in entry and section != "structures" or "is_a" in entry and section == "structures":
                errors.append(
                    f"{section} {term}: {'part_of' if 'part_of' in entry else 'is_a'} belongs to another section"
                )
            parent = entry.get(PARENT[section])
            if parent is not None and parent not in terms:
                errors.append(f"{section} {term}: parent {parent} is no term of {section}")
            errors += [f"{section} {term}: no reference {r}" for r in entry.get("refs", []) if r not in references]
            errors += [
                f"{section} {term}: any_of {t} is no term of {section}"
                for t in entry.get("any_of", [])
                if t not in terms
            ]
    if not errors:
        for section, terms in sections.items():
            for term in terms:
                chain = [term]
                while (parent := terms[chain[-1]].get(PARENT[section])) is not None:
                    if parent in chain:
                        errors.append(f"{section}: cycle {' -> '.join([*chain, parent])}")
                        break
                    chain.append(parent)
    claims = set()
    for i, claim in enumerate(content.get("markers", [])):
        where = f"claim {i + 1} ({claim['gene']} marks {claim['marks']})"
        if claim["marks"] not in seen:
            errors.append(f"{where}: {claim['marks']} is no term")
        for key, section in (("in_cell_types", "cell_types"), ("in_structures", "structures")):
            errors += [
                f"{where}: {t} is no term of {section}" for t in claim.get(key, []) if t not in sections[section]
            ]
        errors += [f"{where}: no reference {r}" for r in claim.get("refs", []) if r not in references]
        key = (
            claim["gene"],
            claim["marks"],
            tuple(claim.get("in_cell_types", [])),
            tuple(claim.get("in_structures", [])),
        )
        if key in claims:
            errors.append(f"{where}: duplicate claim")
        claims.add(key)
    return errors


def section(markers: dict, term: str) -> str | None:
    """The section of the marker file that holds ``term``, or None."""
    return next((s for s in SECTIONS if term in markers.get(s, {})), None)


def above(markers: dict, term: str) -> list[str]:
    """A term and the terms above it, nearest first; empty for a name that is no term."""
    where = section(markers, term)
    chain = []
    while where and term is not None:
        chain.append(term)
        term = markers[where][term].get(PARENT[where])
    return chain


def members(markers: dict, term: str) -> list[str]:
    """The terms a combined term (``any_of``) stands for; a plain term stands for itself."""
    where = section(markers, term)
    return markers[where][term].get("any_of", [term]) if where else [term]


def related(markers: dict, a: str, b: str) -> bool:
    """Whether one term is the other or above it; a combined term is related to whatever one of its members is."""
    return any(
        x in above(markers, y) or y in above(markers, x)
        for x in {a, *members(markers, a)}
        for y in {b, *members(markers, b)}
    )


def claims(markers: dict, *, gene: str | None = None, term: str | None = None) -> pd.DataFrame:
    """The marker file's claims, optionally of one gene and/or for one term.

    With the contexts they hold in, their references or the central gene they stand in for, and whether they come
    from the central or the local file.
    """
    rows = [
        {
            "gene": m["gene"],
            "marks": m["marks"],
            "in_cell_types": ", ".join(m.get("in_cell_types", [])),
            "in_structures": ", ".join(m.get("in_structures", [])),
            "refs": ", ".join(m.get("refs", [])),
            "proxy_for": m.get("proxy_for", ""),
            "source": "local" if m.get("local") else "central",
        }
        for m in markers["markers"]
        if (gene is None or m["gene"] == gene) and (term is None or m["marks"] == term)
    ]
    columns = ["gene", "marks", "in_cell_types", "in_structures", "refs", "proxy_for", "source"]
    return pd.DataFrame(rows, columns=columns)
