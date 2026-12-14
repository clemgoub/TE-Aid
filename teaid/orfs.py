"""Open reading frames, found as EMBOSS ``getorf`` finds them.

Until December 2026 TE-Aid ran ``getorf`` from EMBOSS, as v1 did. It now
finds the same ORFs itself, so EMBOSS is no longer a dependency. The rules
are those of ``getorf`` run with v1's options (``-find 0``, ``-minsize``,
``-reverse``):

- An ORF is a stretch of one reading frame between two stop codons, or
  between an end of the sequence and a stop codon, translated with the
  standard genetic code. It need not start with ATG.
- ``getorf`` rounds ``-minsize`` down to whole codons: an ORF is kept when it
  has at least ``min_size // 3`` codons, the stop codon not counted.
- A codon with ambiguous bases translates to the amino acid that all its
  readings share, and to X when they differ. For 13 codons ``getorf`` gives
  another answer; TE-Aid copies it (``_GETORF``).
- With ``reverse``, the reverse complement is searched too.

``tests/data/getorf_*`` hold what ``getorf`` 6.6.0 reports for 44 test
sequences and for every codon; the tests check that TE-Aid gives the same.

Panel 5 relies on the ORFs being stretches between stop codons: two domains
in one reading frame cannot overlap, and an ORF rectangle ends at the base
where the frame closes.

The ORF track and the protein homology row answer different questions: an
ORF shows an intact open frame, while a translated pHMM search finds homology
whether or not the frame survived. A pseudogenised copy shows protein homology
and no ORF.
"""

from __future__ import annotations

import itertools
from dataclasses import dataclass
from functools import lru_cache

# The standard genetic code, codons in TCAG order.
_BASES = "TCAG"
_AMINO_ACIDS = "FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG"
_CODE = {"".join(codon): amino for codon, amino
         in zip(itertools.product(_BASES, repeat=3), _AMINO_ACIDS)}

# The bases each IUPAC code stands for.
_IUPAC = {"A": "A", "C": "C", "G": "G", "T": "T", "U": "T", "R": "AG", "Y": "CT",
          "S": "CG", "W": "AT", "K": "GT", "M": "AC", "B": "CGT", "D": "AGT",
          "H": "ACT", "V": "ACG", "N": "ACGT"}
_COMPLEMENT = str.maketrans("ACGTURYSWKMBDHVNacgturyswkmbdhvn",
                            "TGCAAYRSWMKVHDBNtgcaayrswmkvhdbn")

# The 13 codons that getorf 6.6.0 translates otherwise than by the rule above,
# read from its output for all 3,375 codons of A, C, G, T and the 11 ambiguity
# codes (tests/data/getorf_codons.tsv). Two of them change where an ORF ends:
# TRA, whose readings TAA and TGA are both stops, is not a stop for getorf,
# and TRR, which can read TGG (W), is.
_GETORF = {
    "ATS": "I", "ATW": "X", "MGA": "X", "MGG": "X", "MGN": "R", "MGR": "X",
    "TRA": "X", "TRR": "*", "WSN": "S", "YTA": "X", "YTG": "X", "YTN": "L",
    "YTR": "X",
}


@dataclass(slots=True)
class ORF:
    """One open reading frame on the consensus, 0-based half-open."""

    start: int
    end: int
    strand: str  # '+' or '-'
    peptide: str = ""

    @property
    def length_nt(self) -> int:
        return self.end - self.start

    @property
    def length_aa(self) -> int:
        return len(self.peptide) if self.peptide else self.length_nt // 3

    def coordinates_1based(self) -> tuple[int, int]:
        return self.start + 1, self.end


@lru_cache(maxsize=None)
def translate(codon: str) -> str:
    """The amino acid of one codon, ``*`` for a stop, as ``getorf`` translates it."""
    codon = codon.upper()
    if codon in _GETORF:
        return _GETORF[codon]
    try:
        first, second, third = (_IUPAC[base] for base in codon)
    except (KeyError, ValueError):
        return "X"
    amino = {_CODE[a + b + c] for a in first for b in second for c in third}
    return amino.pop() if len(amino) == 1 else "X"


def find_orfs(
    sequence: str,
    name: str = "consensus",
    *,
    min_size: int = 400,
    reverse: bool = True,
) -> list[ORF]:
    """The ORFs of a consensus, sorted by position.

    ``min_size`` is in nucleotides and matches v1's ``--min-orf`` default of
    400. ``name`` is unused; it remains so that callers written for the
    ``getorf`` version still work.
    """
    codons = max(1, min_size // 3)
    found = [ORF(start, end, "+", peptide)
             for start, end, peptide in _one_strand(sequence, codons)]
    if reverse:
        length = len(sequence)
        complement = sequence.translate(_COMPLEMENT)[::-1]
        found += [ORF(length - end, length - start, "-", peptide)
                  for start, end, peptide in _one_strand(complement, codons)]
    return sorted(found, key=lambda o: (o.start, o.end))


def _one_strand(sequence: str, codons: int):
    """(start, end, peptide) of each ORF of at least ``codons`` codons on one strand."""
    for frame in range(3):
        start, peptide = frame, []
        for position in range(frame, len(sequence) - 2, 3):
            amino = translate(sequence[position:position + 3])
            if amino != "*":
                peptide.append(amino)
                continue
            if len(peptide) >= codons:
                yield start, position, "".join(peptide)
            start, peptide = position + 3, []
        if len(peptide) >= codons:
            yield start, start + 3 * len(peptide), "".join(peptide)
