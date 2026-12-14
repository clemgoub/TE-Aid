"""ORFs as EMBOSS getorf reports them.

The files in tests/data were written by getorf 6.6.0 (MacPorts) on
2026-12-14, while TE-Aid still called it: ``getorf_cases.fa`` holds 44 test
sequences (random, with ambiguity codes and lower case, plus edge cases),
``getorf_expected.tsv`` the ORFs getorf reported for each at seven values of
-minsize, with and without -reverse, and ``getorf_codons.tsv`` its
translation of every codon of A, C, G, T and the 11 ambiguity codes.
"""

from __future__ import annotations

import csv
from collections import defaultdict
from pathlib import Path

import pytest

from teaid import orfs

DATA = Path(__file__).parent / "data"


def cases() -> dict[str, str]:
    sequences, name = {}, None
    for line in (DATA / "getorf_cases.fa").read_text().splitlines():
        if line.startswith(">"):
            name = line[1:]
            sequences[name] = ""
        else:
            sequences[name] += line
    return sequences


def expected() -> dict[tuple[str, int, bool], list[tuple]]:
    found = defaultdict(list)
    with (DATA / "getorf_expected.tsv").open() as handle:
        for row in csv.DictReader(handle, delimiter="\t"):
            key = (row["name"], int(row["min_size"]), row["reverse"] == "1")
            found[key].append((int(row["start"]), int(row["end"]), row["strand"], row["peptide"]))
    return found


MIN_SIZES = (30, 75, 397, 398, 399, 400, 401)


class TestSameAsGetorf:
    @pytest.mark.parametrize("min_size", MIN_SIZES)
    @pytest.mark.parametrize("reverse", [True, False])
    def test_every_case_gives_getorfs_orfs(self, min_size, reverse):
        want = expected()
        for name, sequence in cases().items():
            got = [(o.start, o.end, o.strand, o.peptide)
                   for o in orfs.find_orfs(sequence, min_size=min_size, reverse=reverse)]
            assert sorted(got) == sorted(want[(name, min_size, reverse)]), name

    def test_every_codon_translates_as_in_getorf(self):
        with (DATA / "getorf_codons.tsv").open() as handle:
            rows = list(csv.DictReader(handle, delimiter="\t"))
        assert len(rows) == 15 ** 3
        wrong = [(r["codon"], r["amino_acid"], orfs.translate(r["codon"])) for r in rows
                 if orfs.translate(r["codon"]) != r["amino_acid"]]
        assert wrong == []

    def test_the_fixture_exercises_ambiguity_and_both_strands(self):
        rows = [orf for found in expected().values() for orf in found]
        assert {strand for _, _, strand, _ in rows} == {"+", "-"}
        assert any("X" in peptide for *_, peptide in rows)
        assert any(c.islower() for c in "".join(cases().values()))


class TestRules:
    def test_min_size_is_rounded_down_to_whole_codons(self):
        """getorf keeps 132 codons (396 nt) at -minsize 396, 397 and 398."""
        sequence = "GCT" * 132 + "TAA"
        for min_size, kept in ((396, True), (397, True), (398, True), (399, False)):
            found = orfs.find_orfs(sequence, min_size=min_size, reverse=False)
            assert any(o.start == 0 and o.end == 396 for o in found) is kept, min_size

    def test_a_reverse_orf_is_placed_on_the_forward_coordinates(self):
        # The reverse complement is ATG, 41 x GCT, TAA: on the minus strand an
        # ORF of 42 codons, MAA..., that covers the forward bases 4 to 129.
        sequence = "TTA" + "AGC" * 41 + "CAT"
        minus = [(o.start, o.end, o.peptide) for o in orfs.find_orfs(sequence, min_size=120)
                 if o.strand == "-"]
        assert (3, 129, "M" + "A" * 41) in minus

    def test_case_does_not_matter(self):
        sequence = cases()["case00"]
        upper = orfs.find_orfs(sequence.upper(), min_size=30)
        lower = orfs.find_orfs(sequence.lower(), min_size=30)
        assert upper == lower

    def test_ambiguous_stops_follow_getorf(self):
        """TRA reads TAA or TGA, both stops, but getorf does not stop on it."""
        assert orfs.translate("TRA") == "X" and orfs.translate("TAR") == "*"
