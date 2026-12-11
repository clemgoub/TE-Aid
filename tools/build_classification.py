#!/usr/bin/env python3
"""Build TE-Aid's class nomenclature tables from the Dfam classification.

The source is https://github.com/Dfam-consortium/dfam-classification (CC0),
read from a checkout (``--source DIR``) or fetched at a tag (``--ref``). These
files are used:

- ``VERSION`` and ``releases/<version>/TEClasses.tsv``: the current terms, each
  with its ``DFC:`` identifier, its lineage, its RepeatMasker type and subtype,
  and its equivalents in Wicker et al. 2007, Curcio and Derbyshire, and Piegu
  et al.
- ``releases/<version>/paths.tsv`` and ``terms.tsv``: every lineage a term has
  had, and what replaces a term that was retired.
- ``releases/<earlier>/TEClasses.tsv``: the labels of earlier releases.
- ``synonyms.tsv``: other names for a term.
- ``legacy/dfam-4.0-api-classes.json``: the aliases and RepBase equivalents
  Dfam 4.0 listed, which later releases no longer carry.

Writes two files into ``--out`` (default ``teaid/data``):

- ``classification.tsv``: one row per current label, with its identifier, its
  Wicker three-letter code and its lineage.
- ``class_aliases.tsv``: other names for a label: the labels and lineages of
  earlier releases, synonyms, term names and subtypes, Dfam 4.0's aliases and
  RepBase equivalents, a few general names, a retired RepeatMasker label,
  TE-Aid's own Pfam orders and Wicker codes.

Usage::

    tools/build_classification.py --source ~/src/dfam-classification
    tools/build_classification.py --ref v2.0.0
"""
from __future__ import annotations

import argparse
import csv
import datetime
import json
import re
import subprocess
import sys
import urllib.error
import urllib.request
from collections import Counter
from dataclasses import dataclass, field
from pathlib import Path

REPOSITORY = "https://github.com/Dfam-consortium/dfam-classification"
RAW = "https://raw.githubusercontent.com/Dfam-consortium/dfam-classification"
LEGACY = "legacy/dfam-4.0-api-classes.json"
OUT = Path(__file__).resolve().parent.parent / "teaid" / "data"

# te_order values of teaid/data/te_domains.tsv that have one Dfam label. The
# others (Class I, DIRS/Crypton, TIR/KDZ, domesticated) cover several classes
# or none, and stay as they are.
TEAID_ORDERS = {
    "TIR/Tc1-mariner": "DNA/TcMar",
    "TIR/hAT": "DNA/hAT",
    "TIR/Mutator": "DNA/MULE",
    "TIR/CACTA": "DNA/CMC",
    "TIR/PIF-Harbinger": "DNA/PIF",
    "TIR/P-element": "DNA/P",
}

# RepeatClassifier's label table of 2022-03-28 maps this label to the
# Penelope-like_Elements lineage. Dfam labels that lineage PLE, and RepeatPeps
# still uses the old label. No release of the classification lists it.
RETIRED_LABELS = {"LINE/Penelope": "PLE"}

# General names RepBase and the literature use, which no file of the
# classification lists. Helitron also gives the Wicker code DHH its label.
# RC was the label of the Helicase term until release 1.0.0. That term is now
# HUH_Transposase, with no label of its own or above it, so RC is read as the
# Rolling_Circle term, the Helitrons.
GENERAL_NAMES = {
    "RC": "DNA/RC-Helitron",
    "Helitron": "DNA/RC-Helitron",
    "Penelope": "PLE",
    "LTR Retrotransposon": "LTR",
    "Non-LTR Retrotransposon": "LINE",
    "Endogenous Retrovirus": "LTR/ERV",
    "DNA transposon": "DNA",
}

CLASS_COLUMNS = ("label", "dfc_id", "wicker", "wicker_from", "lineage",
                 "curcio_derbyshire", "piegu")
ALIAS_COLUMNS = ("alias", "label", "source")
WICKER_CODE = re.compile(r"[DR][A-Z]{2}")


@dataclass
class Inputs:
    """The files of one state of the classification repository."""

    version: str
    classes: list[dict]  # releases/<version>/TEClasses.tsv
    paths: list[dict]  # releases/<version>/paths.tsv
    terms: list[dict]  # terms.tsv
    synonyms: list[dict]  # synonyms.tsv
    earlier: dict[str, list[dict]] = field(default_factory=dict)  # version -> TEClasses.tsv
    legacy: dict | None = None  # Dfam 4.0's tree, as its API served it


def table(text: str) -> list[dict]:
    return list(csv.DictReader((line for line in text.splitlines() if not line.startswith("#")),
                               delimiter="\t"))


def load(read) -> Inputs:
    """Read the repository through ``read(relative_path) -> text``."""
    version = read("VERSION").strip()
    paths = table(read(f"releases/{version}/paths.tsv"))
    releases = {r[key] for r in paths for key in ("first_version", "last_version") if r[key]}
    try:
        legacy = json.loads(read(LEGACY))
    except (OSError, urllib.error.URLError):
        legacy = None
    return Inputs(
        version=version,
        classes=table(read(f"releases/{version}/TEClasses.tsv")),
        paths=paths,
        terms=table(read("terms.tsv")),
        synonyms=table(read("synonyms.tsv")),
        earlier={v: table(read(f"releases/{v}/TEClasses.tsv")) for v in sorted(releases - {version})},
        legacy=legacy,
    )


def label_of(node: dict) -> str | None:
    """The RepeatMasker label of a term: ``Type/SubType``, or ``Type`` alone."""
    kind, sub = node.get("repeatmasker_type"), node.get("repeatmasker_subtype")
    if not kind:
        return None
    return f"{kind}/{sub}" if sub else kind


def wicker_code(text: str | None) -> str:
    """Dfam's Wicker equivalent as a three-letter code.

    Dfam writes ``R/I (LINE)/L (L1)``; the code is the first letter of each
    level. Where Dfam gives one or two levels, the rest is X: Wicker et al.
    2007 ask for "an X" at any level left uncertain.
    """
    if not text:
        return ""
    letters = "".join(part.strip().split()[0] for part in text.split("/") if part.strip())
    return (letters + "XXX")[:3]


def is_code(synonym: dict) -> bool:
    """Whether a row of synonyms.tsv lists a Wicker code.

    Dfam files the codes as related synonyms. DRE and RTE have the same shape
    but are exact or narrow synonyms: names of clades.
    """
    return synonym["scope"] == "related" and bool(WICKER_CODE.fullmatch(synonym["synonym"].strip()))


def legacy_nodes(root: dict | None) -> list[dict]:
    nodes: list[dict] = []

    def walk(node: dict) -> None:
        nodes.append(node)
        for child in node.get("children") or []:
            walk(child)

    if root:
        walk(root)
    return nodes


def build(inputs: Inputs) -> tuple[list[dict], list[dict], list[str]]:
    """The classification rows, the alias rows, and what was left out and why."""
    skipped: list[str] = []
    nodes = [dict(row, name=row["full_name"].rpartition(";")[2]) for row in inputs.classes]
    by_lineage = {n["full_name"]: n for n in nodes}
    by_id = {n["id"]: n for n in nodes}
    terms = {t["id"]: t for t in inputs.terms}
    codes: dict[str, list[str]] = {}  # a Wicker code listed as a synonym of a term
    for row in inputs.synonyms:
        if is_code(row):
            codes.setdefault(row["id"], []).append(row["synonym"].strip())

    def ancestors(node: dict) -> list[dict]:
        parts = node["full_name"].split(";")
        found = (by_lineage.get(";".join(parts[:i])) for i in range(1, len(parts)))
        return [n for n in found if n is not None]

    def label_above(node: dict | None) -> str | None:
        """The term's label, or the label of its nearest labelled ancestor."""
        if node is None:
            return None
        for candidate in [node] + ancestors(node)[::-1]:
            if label_of(candidate):
                return label_of(candidate)
        return None

    def current(term_id: str) -> dict | None:
        """The current term an identifier stands for, following what replaced it."""
        seen: set[str] = set()
        while term_id and term_id not in by_id and term_id not in seen:
            seen.add(term_id)
            term = terms.get(term_id, {})
            term_id = term.get("replaced_by") or term.get("consider") or ""
        return by_id.get(term_id)

    def own_wicker(node: dict) -> str:
        """The code Dfam gives this term itself, or "".

        Usually the Wicker equivalent. A few terms have none but list the code
        as a synonym (PIF-Harbinger lists DTH), and that is used instead.
        """
        if node.get("wicker_equiv"):
            return wicker_code(node["wicker_equiv"])
        return next(iter(codes.get(node["id"], [])), "")

    def wicker_of(node: dict) -> tuple[str, str]:
        """(code, where it came from): the term's own, or its nearest ancestor's."""
        if own_wicker(node):
            return own_wicker(node), "dfam"
        for ancestor in reversed(ancestors(node)):
            if own_wicker(ancestor):
                return own_wicker(ancestor), "parent"
        return "", ""

    rows: dict[str, dict] = {}
    for node in nodes:
        label = label_of(node)
        if not label:
            continue
        code, source = wicker_of(node)
        rows[label] = {
            "label": label, "dfc_id": node["id"], "wicker": code, "wicker_from": source,
            "lineage": node["full_name"],
            "curcio_derbyshire": node.get("curcio_derbyshire_equiv") or "",
            "piegu": node.get("piegu_equiv") or "",
        }
    depth = {label: row["lineage"].count(";") for label, row in rows.items()}

    taken = {label.casefold() for label in rows} | {n["full_name"].casefold() for n in nodes}
    aliases: dict[str, tuple[str, str, str]] = {}

    def add(alias: str, label: str | None, source: str) -> None:
        key = alias.strip().casefold()
        if not key or key in taken or label not in rows:
            return
        if key in aliases:
            if aliases[key][1] != label:
                skipped.append(f"alias {alias!r} kept for {aliases[key][1]} ({aliases[key][2]}), "
                               f"not {label} ({source})")
            return
        aliases[key] = (alias.strip(), label, source)

    # A label or a lineage of an earlier release names a term by its identifier.
    # The alias is that term's label today, the label of the term that replaced
    # it, or the nearest label above: LTR/TRIM, which no term carries any more,
    # reads as LTR.
    for version, classes in sorted(inputs.earlier.items(), reverse=True):
        for row in classes:
            if label_of(row):
                target = label_above(current(row["id"]))
                if target is None and label_of(row) not in GENERAL_NAMES:
                    skipped.append(f"{version} label {label_of(row)!r} has no label today")
                add(label_of(row), target, f"dfam classification {version} label")
    for row in inputs.paths:
        if row["path"] not in by_lineage:
            add(row["path"], label_above(current(row["id"])),
                f"dfam classification {row['last_version'] or row['first_version']} lineage")

    # Dfam 4.0 listed aliases and RepBase equivalents on its nodes; later
    # releases dropped both. A node is found again through its lineage.
    id_of_path = {row["path"]: row["id"] for row in inputs.paths}
    carriers: dict[str, list[dict]] = {}
    for old in legacy_nodes(inputs.legacy):
        node = current(id_of_path.get(old["full_name"].removeprefix("root;"), ""))
        if node is None or not label_of(old):
            continue
        for alias in (old.get("aliases") or "").split(","):
            if not WICKER_CODE.fullmatch(alias.strip()):
                add(alias, label_above(node), "dfam 4.0 alias")
        if old.get("repbase_equiv") and node not in carriers.setdefault(old["repbase_equiv"], []):
            carriers[old["repbase_equiv"]].append(node)
    # Several nodes can share one RepBase equivalent. It then stands for the
    # nearest labelled term above all of them: DNA/Mariner for TcMar, which
    # every TcMar-* sits under.
    for equivalent, sharing in carriers.items():
        lineages = [n["full_name"].split(";") for n in sharing]
        common = lineages[0]
        for lineage in lineages[1:]:
            same = 0
            while same < min(len(common), len(lineage)) and common[same] == lineage[same]:
                same += 1
            common = common[:same]
        target = None
        while common and target is None:
            target = label_above(by_lineage.get(";".join(common)))
            common = common[:-1]
        if target:
            add(equivalent, target, "dfam 4.0 repbase_equiv")
        elif equivalent.casefold() not in taken and equivalent.casefold() not in aliases:
            skipped.append(f"RepBase equivalent {equivalent!r} has no labelled term above: "
                           + ", ".join(label_above(n) or n["name"] for n in sharing[:6]))

    # A broad synonym names something wider than the term, so it is no alias.
    # Wicker codes are handled last, with the codes of the equivalents.
    for row in inputs.synonyms:
        if row["scope"] != "broad" and not is_code(row):
            add(row["synonym"], label_above(current(row["id"])), f"dfam synonym ({row['scope']})")

    # The last element of a lineage, where one term alone has it: Gypsy for
    # LTR/Gypsy. Names of one or two letters (I, Q) are left out.
    names = Counter(n["name"].casefold() for n in nodes)
    for node in nodes:
        if label_of(node) and len(node["name"]) > 2 and names[node["name"].casefold()] == 1:
            add(node["name"], label_of(node), "dfam term name")

    # The subtype alone, where one label has it: L1 for LINE/L1, Copia for
    # LTR/Copia. R1 is left out, being a LINE and a SINE; so are I, P and U.
    subtypes = Counter(label.partition("/")[2].casefold() for label in rows)
    for label in rows:
        subtype = label.partition("/")[2]
        if len(subtype) > 1 and subtypes[subtype.casefold()] == 1:
            add(subtype, label, "label subtype")

    for alias, label in GENERAL_NAMES.items():
        add(alias, label, "general name")
    for alias, label in RETIRED_LABELS.items():
        add(alias, label, "repeatclassifier 2022")
    for alias, label in TEAID_ORDERS.items():
        add(alias, label, "te_domains.tsv")

    # A Wicker code read as input. It is coarser than a Dfam label (RST covers
    # 28 of them), so it stands for one label only when Dfam points at one: the
    # label above all the others carrying the code, or the one Dfam's own text
    # names, "L1" in "R/I (LINE)/L (L1)". A code with two X names a class only
    # and is left out.
    sharing_code: dict[str, list[dict]] = {}
    for node in nodes:
        if label_of(node) and rows[label_of(node)]["wicker"]:
            sharing_code.setdefault(rows[label_of(node)]["wicker"], []).append(node)
    for code, sharing in sorted(sharing_code.items()):
        if code.endswith("XX"):
            continue
        top = min(sharing, key=lambda n: depth[label_of(n)])
        below = top["full_name"] + ";"
        text = next((n["wicker_equiv"] for n in sharing if n.get("wicker_equiv")), "")
        named = text.rsplit("(", 1)[-1].rstrip(") ").casefold() if "(" in text else ""
        by_name = [n for n in sharing if named and named in (
            n["name"].casefold(), label_of(n).casefold(), label_of(n).rpartition("/")[2].casefold())]
        if all(n is top or n["full_name"].startswith(below) for n in sharing):
            add(code, label_of(top), "wicker code")
        elif len(by_name) == 1:
            add(code, label_of(by_name[0]), "wicker code")
        elif named in aliases:
            add(code, aliases[named][1], "wicker code")
        else:
            skipped.append(f"Wicker code {code} stands for no single label: "
                           + ", ".join(label_of(n) for n in sharing[:6])
                           + (" ..." if len(sharing) > 6 else ""))
    # A code Dfam lists as a synonym of a current labelled term, where the
    # rule above gave it no label.
    for term_id, listed in codes.items():
        if term_id in by_id and label_of(by_id[term_id]):
            for code in listed:
                if code.casefold() not in aliases:
                    add(code, label_of(by_id[term_id]), "wicker code")

    alias_rows = [dict(zip(ALIAS_COLUMNS, value)) for value in aliases.values()]
    return list(rows.values()), alias_rows, skipped


def write(path: Path, columns, rows: list[dict], header: list[str]) -> None:
    with path.open("w", newline="") as handle:
        for line in header:
            handle.write(f"# {line}\n")
        writer = csv.DictWriter(handle, columns, delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def reader(source: str | None, ref: str):
    """(read, where from) for a checkout, or for the repository at ``ref``."""
    if source:
        root = Path(source)
        commit = subprocess.run(["git", "-C", str(root), "rev-parse", "--short", "HEAD"],
                                capture_output=True, text=True).stdout.strip()
        return (lambda rel: (root / rel).read_text()), (f"commit {commit}" if commit else "a copy")

    def fetch(rel: str) -> str:
        with urllib.request.urlopen(f"{RAW}/{ref}/{rel}", timeout=120) as response:
            return response.read().decode()

    return fetch, f"ref {ref}"


def main(argv=None) -> int:
    parser = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    parser.add_argument("--source", help="a checkout of the classification repository")
    parser.add_argument("--ref", default="main",
                        help="without --source, the tag or branch to fetch (default: main)")
    parser.add_argument("--out", default=str(OUT), help="directory to write the two tables into")
    args = parser.parse_args(argv)

    read, origin = reader(args.source, args.ref)
    inputs = load(read)
    classes, aliases, skipped = build(inputs)
    provenance = [
        "Built by tools/build_classification.py; do not edit by hand.",
        f"Dfam classification {inputs.version}, {REPOSITORY} ({origin}), CC0, "
        f"read {datetime.date.today().isoformat()}.",
    ]
    out = Path(args.out)
    write(out / "classification.tsv", CLASS_COLUMNS, classes, provenance + [
        "label: the Dfam/RepeatMasker label. dfc_id: the term's identifier in the classification.",
        "wicker: the three-letter code of Wicker et al. 2007 (class, order, superfamily), X where",
        "  Dfam leaves a level open. wicker_from: dfam, or parent when taken from the nearest ancestor.",
    ])
    write(out / "class_aliases.tsv", ALIAS_COLUMNS, aliases, provenance + [
        "Other names for a label in classification.tsv. A name that is itself a label is not listed.",
    ])

    source = Counter(row["wicker_from"] or "none" for row in classes)
    print(f"Dfam classification {inputs.version}: {len(classes)} labels")
    print(f"Wicker code: {source['dfam']} from Dfam, {source['parent']} from a parent, "
          f"{source['none']} without")
    print(f"{len(aliases)} aliases: " + ", ".join(
        f"{n} {s}" for s, n in Counter(a['source'] for a in aliases).most_common()))
    if inputs.legacy is None:
        print(f"{LEGACY} not found: no Dfam 4.0 aliases or RepBase equivalents", file=sys.stderr)
    for line in skipped:
        print(f"left out: {line}", file=sys.stderr)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
