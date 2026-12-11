"""One name for each TE class, whatever name the input used.

A class label reaches TE-Aid in several vocabularies: the Dfam/RepeatMasker
label on a consensus header or a RepeatPeps protein (``LINE/L1``), a RepBase
term (``Polinton``), a Wicker code (``DTA``), a Dfam lineage on a seed
alignment, or the orders of TE-Aid's own Pfam table (``TIR/hAT``).
:func:`resolve` maps any of them to one :class:`TEClass`, and the sheet prints
its Dfam/RepeatMasker label with the Wicker three-letter code beside it.

The tables are ``data/classification.tsv`` and ``data/class_aliases.tsv``,
built by ``tools/build_classification.py`` from the Dfam classification
(https://github.com/Dfam-consortium/dfam-classification). TE-Aid prints the
label of the release the tables were built from. The Dfam 4.0 families and
RepeatPeps still carry the labels of the release before, so :func:`resolve`
reads those too and returns the current label: ``LINE/Dualen`` reads as
``LINE/RandI``, ``LTR/DIRS`` as ``YR/DIRS``.

A name that resolves to nothing is shown as given.
"""

from __future__ import annotations

import csv
from dataclasses import dataclass
from functools import lru_cache
from pathlib import Path

DATA = Path(__file__).parent / "data"
SEPARATOR = " · "


@dataclass(frozen=True, slots=True)
class TEClass:
    """One row of ``classification.tsv``."""

    label: str  # the Dfam/RepeatMasker label, e.g. LINE/L1
    dfc_id: str  # the term's identifier in the Dfam classification, e.g. DFC:0000127
    wicker: str  # Wicker et al. 2007 three-letter code, e.g. RIL; "" when Dfam gives none
    wicker_from: str  # "dfam", or "parent" when taken from the nearest ancestor
    lineage: str  # the Dfam lineage

    @property
    def short(self) -> str:
        """``LINE/L1 · RIL``, or the label alone when it has no Wicker code."""
        return f"{self.label}{SEPARATOR}{self.wicker}" if self.wicker else self.label


@dataclass(frozen=True, slots=True)
class _Tables:
    by_label: dict[str, TEClass]
    by_alias: dict[str, TEClass]
    by_lineage: dict[str, TEClass]
    by_wicker: dict[str, TEClass]


def _rows(path: Path) -> list[dict]:
    with path.open(newline="") as handle:
        return list(csv.DictReader((line for line in handle if not line.startswith("#")),
                                   delimiter="\t"))


@lru_cache(maxsize=1)
def _tables() -> _Tables:
    classes = [
        TEClass(r["label"], r["dfc_id"], r["wicker"], r["wicker_from"], r["lineage"])
        for r in _rows(DATA / "classification.tsv")
    ]
    by_label = {c.label.casefold(): c for c in classes}
    by_alias: dict[str, TEClass] = {}
    # A Wicker code is coarser than a Dfam label, so the table lists a code as
    # an alias only where Dfam points at one label for it. Those are kept
    # apart as well, to read a code used as a subtype (DNA/DTA).
    by_wicker: dict[str, TEClass] = {}
    for row in _rows(DATA / "class_aliases.tsv"):
        target = by_label.get(row["label"].casefold())
        if target is not None:
            by_alias.setdefault(row["alias"].casefold(), target)
            if row["source"] == "wicker code" or row["alias"] == target.wicker:
                by_wicker[row["alias"].casefold()] = target
    by_lineage = {c.lineage.casefold(): c for c in classes if c.lineage}
    return _Tables(by_label, by_alias, by_lineage, by_wicker)


def resolve(name: str | None) -> TEClass | None:
    """The class a name stands for, or None when no table knows it.

    Tried in this order: a Dfam/RepeatMasker label; another name for one (a
    label of an earlier release, a synonym, a RepBase equivalent, a TE-Aid
    Pfam order); a Dfam lineage of this release or an earlier one, or the
    nearest labelled ancestor of one; a Wicker code, alone or
    as a subtype (``DNA/DTA``); a type with an ``unknown`` subtype
    (``LTR/unknown``); and last the keywords of a RepBase line
    (``Gypsy; LTR Retrotransposon; Transposable Element``), first match wins.
    Case and a trailing ``?`` are ignored.
    """
    if not name:
        return None
    key = name.strip().rstrip("?").strip().casefold()
    if not key:
        return None
    tables = _tables()
    found = tables.by_label.get(key) or tables.by_alias.get(key) or tables.by_lineage.get(key)
    if found is not None:
        return found

    if _is_lineage(key):
        parts = key.removeprefix("root;").split(";")
        while parts:
            found = tables.by_lineage.get(";".join(parts)) or tables.by_alias.get(";".join(parts))
            if found is not None:
                return found
            parts.pop()
        return None

    if "/" in key:
        kind, _, sub = key.partition("/")
        if sub in tables.by_wicker:
            return tables.by_wicker[sub]
        if sub == "unknown":
            return tables.by_label.get(kind) or tables.by_alias.get(kind)
    if ";" in key:
        for keyword in key.split(";"):
            found = resolve(keyword)
            if found is not None:
                return found
    return None


def _is_lineage(key: str) -> bool:
    """Whether a name is written as a Dfam lineage, ``Interspersed_Repeat;...``."""
    return key.startswith("root;") or (";" in key and "_" in key.split(";", 1)[0])


def short(name: str | None) -> str:
    """How the sheet prints a class: ``LINE/L1 · RIL``, or ``name`` when unknown."""
    found = resolve(name)
    return found.short if found is not None else (name or "")


def given_as(name: str | None) -> str:
    """:func:`short`, followed by the input's own name when the label replaces it.

    ``LINE/Dualen`` prints as ``LINE/RandI · RIX (given as LINE/Dualen)``, so a
    curator sees both the homogenised label and what their file said.
    """
    found = resolve(name)
    if found is None:
        return name or ""
    given = name.strip()
    same = given.rstrip("?").strip().casefold() == found.label.casefold()
    # A Dfam lineage names the same class at greater length; repeating it adds nothing.
    if same or _is_lineage(given.casefold()):
        return found.short
    return f"{found.short} (given as {given})"
