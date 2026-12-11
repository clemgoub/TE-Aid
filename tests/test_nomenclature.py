"""teaid.nomenclature and the tables tools/build_classification.py builds for it."""

from __future__ import annotations

import csv
import importlib.util
import re
import sys
from pathlib import Path

import pytest

from teaid import classcheck, nomenclature

ROOT = Path(__file__).resolve().parent.parent
_spec = importlib.util.spec_from_file_location(
    "build_classification", ROOT / "tools" / "build_classification.py")
build = importlib.util.module_from_spec(_spec)
sys.modules["build_classification"] = build
_spec.loader.exec_module(build)


class TestResolve:
    @pytest.mark.parametrize("given, label, wicker", [
        ("LINE/L1", "LINE/L1", "RIL"),
        ("line/l1", "LINE/L1", "RIL"),
        ("LTR/Gypsy?", "LTR/Gypsy", "RLG"),
        ("DNA/hAT-Charlie", "DNA/hAT-Charlie", "DTA"),
        ("DNA/Maverick", "DNA/Maverick", "DMM"),
        ("DNA/RC-Helitron1", "DNA/RC-Helitron1", "DHH"),
        ("YR/DIRS", "YR/DIRS", "RYD"),
        ("DNA/IS607EU", "DNA/IS607EU", ""),
        ("Satellite", "Satellite", ""),
    ])
    def test_a_dfam_label_is_itself(self, given, label, wicker):
        found = nomenclature.resolve(given)
        assert (found.label, found.wicker) == (label, wicker)

    def test_a_label_carries_its_dfam_identifier(self):
        assert nomenclature.resolve("LINE/L1").dfc_id == "DFC:0000127"

    @pytest.mark.parametrize("given, label", [
        ("LINE/Dualen", "LINE/RandI"),         # renamed; the term kept its identifier
        ("LTR/DIRS", "YR/DIRS"),               # moved under another type
        ("RC/Helitron", "DNA/RC-Helitron1"),
        ("LINE/L1-DRE", "LINE/L1-Tx1"),        # retired, and replaced by another term
        ("LINE/RTE-RTE", "LINE/RTE"),
        ("LTR/TRIM", "LTR"),
        ("Other", "Unknown"),
        ("RC", "DNA/RC-Helitron"),             # no term carries it; read as the Helitrons
    ])
    def test_a_label_of_dfam_4_reads_as_the_current_one(self, given, label):
        """The Dfam 4.0 families and RepeatPeps still carry these."""
        assert nomenclature.resolve(given).label == label

    @pytest.mark.parametrize("given, label", [
        ("Polinton", "DNA/Maverick"),          # an alias Dfam 4.0 listed
        ("Gypsy", "LTR/Gypsy"),                # the name of the term
        ("Copia", "LTR/Copia"),                # the subtype of one label only
        ("Zorro", "LINE/L1"),                  # a synonym
        ("non-LTR/L1", "LINE/L1"),             # Dfam 4.0's RepBase equivalent
        ("DNA/Mariner", "DNA/TcMar"),          # shared by every TcMar-*, so it means their parent
        ("DNA/Helitron", "DNA/RC-Helitron"),   # shared by two siblings, so it means their parent
        ("LINE/Penelope", "PLE"),              # the label RepeatPeps still uses
        ("TIR/hAT", "DNA/hAT"),                # an order of te_domains.tsv
        ("TIR", "DNA"),
        ("Non-LTR Retrotransposon", "LINE"),
    ])
    def test_another_name_for_a_label(self, given, label):
        assert nomenclature.resolve(given).label == label

    @pytest.mark.parametrize("given, label", [
        ("RIL", "LINE/L1"), ("RLX", "LTR"), ("DTT", "DNA/TcMar"), ("DHH", "DNA/RC-Helitron"),
        ("DNA/DTA", "DNA/hAT"), ("MITE/DTT", "DNA/TcMar"),    # as EDTA writes them
        ("LTR/unknown", "LTR"),
    ])
    def test_a_wicker_code(self, given, label):
        assert nomenclature.resolve(given).label == label

    def test_a_dfam_lineage_and_its_nearest_labelled_ancestor(self):
        l1 = "Interspersed_Repeat;Transposable_Element;Class_I_Retrotransposition;LINE;Group-1;L1"
        assert nomenclature.resolve(l1).label == "LINE/L1"
        assert nomenclature.resolve("root;" + l1 + ";No_Such_Clade").label == "LINE/L1"
        assert nomenclature.resolve("Artifact").label == "ARTEFACT"
        # No labelled term sits at or above Class I.
        assert nomenclature.resolve(
            "Interspersed_Repeat;Transposable_Element;Class_I_Retrotransposition") is None

    def test_a_lineage_of_dfam_4(self):
        """A seed alignment from Dfam 4.0 states its class this way."""
        old = ("Interspersed_Repeat;Transposable_Element;Class_I_Retrotransposition;LINE;"
               "Group-II;Group-1;L1-like;L1-group;L1")
        assert nomenclature.resolve(old).label == "LINE/L1"
        assert nomenclature.resolve(old + ";No_Such_Clade").label == "LINE/L1"
        dualen = old.rsplit(";", 3)[0] + ";R4-like;Dualen"
        assert nomenclature.resolve(dualen).label == "LINE/RandI"

    def test_a_repbase_keyword_line_is_read_keyword_by_keyword(self):
        line = "Gypsy; LTR Retrotransposon; Transposable Element"
        assert nomenclature.resolve(line).label == "LTR/Gypsy"

    @pytest.mark.parametrize("given", ["Banana/Split", "Class I", "domesticated", "RXX", "", None])
    def test_an_unknown_name_resolves_to_nothing(self, given):
        assert nomenclature.resolve(given) is None


class TestDisplay:
    def test_label_and_code(self):
        assert nomenclature.short("LINE/L1") == "LINE/L1 · RIL"

    def test_a_label_without_a_code_is_printed_alone(self):
        assert nomenclature.short("Satellite") == "Satellite"

    def test_an_unknown_name_is_printed_as_given(self):
        assert nomenclature.short("Banana/Split") == "Banana/Split"
        assert nomenclature.given_as(None) == ""

    def test_a_replaced_name_stays_visible(self):
        assert nomenclature.given_as("LINE/Penelope") == "PLE · RPP (given as LINE/Penelope)"
        assert nomenclature.given_as("LINE/Dualen") == "LINE/RandI · RIX (given as LINE/Dualen)"
        assert nomenclature.given_as("LINE/L1?") == "LINE/L1 · RIL"

    def test_a_lineage_is_not_repeated(self):
        lineage = ("Interspersed_Repeat;Transposable_Element;Class_II_DNA_Transposition;"
                   "DNA_Polymerase;Maverick")
        assert nomenclature.given_as(lineage) == "DNA/Maverick · DMM"


class TestTables:
    """The shipped tables, as tools/build_classification.py wrote them."""

    @staticmethod
    def _rows(name):
        with (nomenclature.DATA / name).open(newline="") as handle:
            return list(csv.DictReader((l for l in handle if not l.startswith("#")),
                                       delimiter="\t"))

    def test_labels_are_unique_and_codes_are_three_letters(self):
        rows = self._rows("classification.tsv")
        labels = [r["label"].casefold() for r in rows]
        assert len(labels) == len(set(labels))
        assert all(re.fullmatch(r"[A-Z]{3}", r["wicker"]) for r in rows if r["wicker"])
        ids = [r["dfc_id"] for r in rows]
        assert len(ids) == len(set(ids)) and all(re.fullmatch(r"DFC:\d{7}", i) for i in ids)

    def test_every_alias_points_at_a_label_and_is_not_one(self):
        labels = {r["label"].casefold() for r in self._rows("classification.tsv")}
        for row in self._rows("class_aliases.tsv"):
            assert row["label"].casefold() in labels, row
            assert row["alias"].casefold() not in labels, row

    def test_each_pfam_order_resolves_or_is_known_to_cover_several_classes(self):
        several = {"Class I", "DIRS/Crypton", "TIR/KDZ", "domesticated"}
        for order in set(classcheck.domain_orders().values()):
            assert (nomenclature.resolve(order) is not None) != (order in several), order

    @pytest.mark.parametrize("label", [
        "DNA/PiggyBac", "DNA/Maverick", "DNA/Crypton", "LINE/Penelope", "LTR/Pao", "LTR/ERVK",
        "DNA/TcMar-Tc1", "DNA/CMC-EnSpm", "LINE/RTE-BovB", "SINE/tRNA", "RC/Helitron", "Unknown",
        "LTR/DIRS", "LTR/Ngaro", "LINE/RTE-X", "LINE/CR1-Zenon", "DNA/Academ-1", "Unknown/TATE",
    ])
    def test_labels_repeatpeps_uses(self, label):
        assert nomenclature.resolve(label) is not None


def term(term_id, lineage, label="", wicker="", **fields):
    """One row of a release's TEClasses.tsv."""
    kind, _, sub = label.partition("/")
    return {"id": term_id, "full_name": lineage, "repeatmasker_type": kind,
            "repeatmasker_subtype": sub, "wicker_equiv": wicker, **fields}


def repository():
    """A cut-down classification: one TIR superfamily, the LINEs and the Helitrons.

    Release 2 renamed Transposase and Dualen, retired DRE in favour of Tx1, and
    took the label RC off the Helicase term.
    """
    current = [
        term("DFC:1", "TE"),
        term("DFC:2", "TE;DDE_Transposase", "DNA", "D"),
        term("DFC:3", "TE;DDE_Transposase;Tc1-Mariner", "DNA/TcMar", "D/T (TIR)/T (Tc1-Mariner)"),
        term("DFC:4", "TE;DDE_Transposase;Tc1-Mariner;Tc1", "DNA/TcMar-Tc1",
             "D/T (TIR)/T (Tc1-Mariner)"),
        term("DFC:5", "TE;DDE_Transposase;Tc1-Mariner;Pogo", "DNA/TcMar-Pogo"),
        term("DFC:6", "TE;DDE_Transposase;PIF-Harbinger", "DNA/PIF"),
        term("DFC:10", "TE;LINE", "LINE", "R/I (LINE)"),
        term("DFC:11", "TE;LINE;L2", "LINE/L2", "R/I (LINE)"),
        term("DFC:12", "TE;LINE;RandI", "LINE/RandI"),
        term("DFC:13", "TE;LINE;Tx1", "LINE/L1-Tx1", "R/I (LINE)/L (L1)"),
        term("DFC:15", "TE;LINE;L1", "LINE/L1", "R/I (LINE)/L (L1)"),
        term("DFC:20", "TE;HUH_Transposase"),
        term("DFC:21", "TE;HUH_Transposase;Rolling_Circle", "DNA/RC-Helitron"),
    ]
    first = [
        term("DFC:2", "TE;Transposase", "DNA"),
        term("DFC:12", "TE;LINE;Dualen", "LINE/Dualen"),
        term("DFC:14", "TE;LINE;DRE", "LINE/L1-DRE"),
        term("DFC:20", "TE;Helicase", "RC"),
    ]
    moved = {"DFC:2": "TE;Transposase", "DFC:12": "TE;LINE;Dualen", "DFC:20": "TE;Helicase"}
    paths = [{"path": t["full_name"], "first_version": "1" if t["id"] not in ("DFC:21",) else "2",
              "last_version": "", "id": t["id"]} for t in current if t["id"] not in moved]
    paths += [{"path": t["full_name"], "first_version": "2", "last_version": "", "id": t["id"]}
              for t in current if t["id"] in moved]
    paths += [{"path": old, "first_version": "1", "last_version": "1", "id": term_id}
              for term_id, old in moved.items()]
    paths.append({"path": "TE;LINE;DRE", "first_version": "1", "last_version": "1", "id": "DFC:14"})
    paths += [{"path": t["full_name"].replace("DDE_Transposase", "Transposase"),
               "first_version": "1", "last_version": "1", "id": t["id"]}
              for t in current if t["id"] in ("DFC:3", "DFC:4", "DFC:5", "DFC:6")]
    terms = [{"id": t["id"], "replaced_by": "", "consider": ""} for t in current]
    terms.append({"id": "DFC:14", "replaced_by": "DFC:13", "consider": ""})
    synonyms = [
        {"id": "DFC:6", "synonym": "DTH", "scope": "related"},
        {"id": "DFC:13", "synonym": "DRE", "scope": "exact"},
        {"id": "DFC:10", "synonym": "non-LTR", "scope": "related"},
        {"id": "DFC:2", "synonym": "Everything", "scope": "broad"},
    ]
    legacy = {"full_name": "root", "children": [
        {"full_name": "root;TE;Transposase;Tc1-Mariner", "repeatmasker_type": "DNA",
         "repeatmasker_subtype": "TcMar", "repbase_equiv": "DNA/Mariner", "aliases": "DTT,Tc1/mariner"},
        {"full_name": "root;TE;Transposase;Tc1-Mariner;Tc1", "repeatmasker_type": "DNA",
         "repeatmasker_subtype": "TcMar-Tc1", "repbase_equiv": "DNA/Mariner"},
        {"full_name": "root;TE;Transposase;Tc1-Mariner;Pogo", "repeatmasker_type": "DNA",
         "repeatmasker_subtype": "TcMar-Pogo", "repbase_equiv": "DNA/Mariner"},
    ]}
    return build.Inputs(version="2", classes=current, paths=paths, terms=terms,
                        synonyms=synonyms, earlier={"1": first}, legacy=legacy)


class TestBuild:
    def _built(self):
        classes, aliases, skipped = build.build(repository())
        return ({r["label"]: r for r in classes},
                {r["alias"]: (r["label"], r["source"]) for r in aliases}, skipped)

    def test_codes_come_from_dfam_or_the_nearest_ancestor(self):
        classes, _, _ = self._built()
        assert (classes["DNA/TcMar-Tc1"]["wicker"], classes["DNA/TcMar-Tc1"]["wicker_from"]) == (
            "DTT", "dfam")
        assert (classes["DNA/TcMar-Pogo"]["wicker"], classes["DNA/TcMar-Pogo"]["wicker_from"]) == (
            "DTT", "parent")
        assert classes["LINE/L2"]["wicker"] == "RIX"   # two levels given, X for the third
        assert classes["DNA"]["wicker"] == "DXX"
        assert classes["DNA/RC-Helitron"]["wicker"] == ""

    def test_a_code_listed_as_a_synonym_is_the_term_s_own(self):
        classes, aliases, _ = self._built()
        assert (classes["DNA/PIF"]["wicker"], classes["DNA/PIF"]["wicker_from"]) == ("DTH", "dfam")
        assert aliases["DTH"] == ("DNA/PIF", "wicker code")

    def test_each_row_has_its_identifier_and_lineage(self):
        classes, _, _ = self._built()
        assert (classes["LINE/RandI"]["dfc_id"], classes["LINE/RandI"]["lineage"]) == (
            "DFC:12", "TE;LINE;RandI")

    def test_an_earlier_label_follows_its_term(self):
        _, aliases, _ = self._built()
        assert aliases["LINE/Dualen"] == ("LINE/RandI", "dfam classification 1 label")
        assert aliases["LINE/L1-DRE"][0] == "LINE/L1-Tx1"      # through replaced_by

    def test_an_earlier_lineage_follows_its_term(self):
        _, aliases, _ = self._built()
        assert aliases["TE;LINE;Dualen"] == ("LINE/RandI", "dfam classification 1 lineage")
        assert aliases["TE;Transposase"][0] == "DNA"
        assert aliases["TE;LINE;DRE"][0] == "LINE/L1-Tx1"
        assert "TE;LINE;L2" not in aliases                      # a current lineage is no alias

    def test_an_earlier_label_no_term_carries_is_a_general_name_or_reported(self):
        _, aliases, skipped = self._built()
        assert aliases["RC"] == ("DNA/RC-Helitron", "general name")
        assert not any("'RC'" in line for line in skipped)

    def test_a_shared_repbase_equivalent_means_the_label_above_its_carriers(self):
        _, aliases, _ = self._built()
        assert aliases["DNA/Mariner"] == ("DNA/TcMar", "dfam 4.0 repbase_equiv")
        assert aliases["Tc1/mariner"] == ("DNA/TcMar", "dfam 4.0 alias")

    def test_synonyms_but_not_broad_ones(self):
        _, aliases, _ = self._built()
        assert aliases["DRE"] == ("LINE/L1-Tx1", "dfam synonym (exact)")   # a clade, not a code
        assert aliases["non-LTR"][0] == "LINE"
        assert "Everything" not in aliases

    def test_term_names_and_subtypes(self):
        _, aliases, _ = self._built()
        assert aliases["Rolling_Circle"] == ("DNA/RC-Helitron", "dfam term name")
        assert aliases["Tc1-Mariner"][0] == "DNA/TcMar"
        assert aliases["TcMar-Pogo"] == ("DNA/TcMar-Pogo", "label subtype")
        # A term name of two letters is no alias, but the subtype of one label is.
        assert aliases["L1"] == ("LINE/L1", "label subtype")
        assert aliases["RIL"] == ("LINE/L1", "wicker code")    # the label Dfam's text names

    def test_the_shipped_table_has_the_builder_s_columns(self):
        with (nomenclature.DATA / "classification.tsv").open() as handle:
            header = next(line for line in handle if not line.startswith("#"))
        assert tuple(header.rstrip("\n").split("\t")) == build.CLASS_COLUMNS
