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


def read(path: str | Path) -> dict:
    """A marker file, checked against its schema and for what the schema cannot express.

    Raises
    ------
    ValueError
        Listing every term, parent or reference that does not resolve, every cycle and every duplicate claim.
    """
    import jsonschema

    content = load_yaml(path)
    jsonschema.validate(content, schema("markers"))
    errors = []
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
            errors += [
                f"{section} {term}: no reference {r}" for r in entry.get("refs", []) if r not in content["references"]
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
    for i, claim in enumerate(content["markers"]):
        where = f"claim {i + 1} ({claim['gene']} marks {claim['marks']})"
        if claim["marks"] not in seen:
            errors.append(f"{where}: {claim['marks']} is no term")
        for key, section in (("in_cell_types", "cell_types"), ("in_structures", "structures")):
            errors += [
                f"{where}: {t} is no term of {section}" for t in claim.get(key, []) if t not in sections[section]
            ]
        errors += [f"{where}: no reference {r}" for r in claim["refs"] if r not in content["references"]]
        key = (
            claim["gene"],
            claim["marks"],
            tuple(claim.get("in_cell_types", [])),
            tuple(claim.get("in_structures", [])),
        )
        if key in claims:
            errors.append(f"{where}: duplicate claim")
        claims.add(key)
    if errors:
        raise ValueError(f"{path}: {len(errors)} problems:\n" + "\n".join(errors))
    return content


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


def related(markers: dict, a: str, b: str) -> bool:
    """Whether one term is the other or above it."""
    return a in above(markers, b) or b in above(markers, a)


def claims(markers: dict, *, gene: str | None = None, term: str | None = None) -> pd.DataFrame:
    """The marker file's claims, optionally of one gene and/or for one term: the contexts they hold in, their refs."""
    rows = [
        {
            "gene": m["gene"],
            "marks": m["marks"],
            "in_cell_types": ", ".join(m.get("in_cell_types", [])),
            "in_structures": ", ".join(m.get("in_structures", [])),
            "refs": ", ".join(m["refs"]),
        }
        for m in markers["markers"]
        if (gene is None or m["gene"] == gene) and (term is None or m["marks"] == term)
    ]
    return pd.DataFrame(rows, columns=["gene", "marks", "in_cell_types", "in_structures", "refs"])
