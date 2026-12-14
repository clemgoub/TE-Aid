"""RMBlast, as the known-TE rows run it.

For the known-TE rows, TE-Aid searches a consensus against known TE families
with ``rmblastn``, RepeatMasker's version of ``blastn``. ``rmblastn`` scores with
RepeatMasker's matrices and adjusts scores for low-complexity sequence; plain
``blastn`` does neither.

TE-Aid installs RMBlast itself (see :mod:`teaid.tools`, which pins the release
and records its checksums). The scoring matrix ships with TE-Aid
(``data/matrices/comparison.matrix``, from RepeatModeler).

RMBlast reports usage statistics to repeatmasker.org, as BLAST+ does to NCBI:
the program version, some options and the sizes of the database and query,
without sequences. TE-Aid leaves that setting alone;
``BLAST_USAGE_REPORT=false`` in the environment turns it off.
"""

from __future__ import annotations

import os
from pathlib import Path

from . import tools

VERSION = tools.RMBLAST.version
MATRIX = Path(__file__).parent / "data" / "matrices" / "comparison.matrix"

# The two programs the known-TE rows run.
PROGRAMS = ("rmblastn", "makeblastdb")

Unavailable = tools.Missing


def ensure(log=tools._stderr) -> dict[str, Path]:
    """Paths of ``rmblastn`` and ``makeblastdb``, installing RMBlast if need be.

    Raises :class:`Unavailable` with a message that says what to do.
    """
    return {program: tools.find(program, log=log) for program in PROGRAMS}


def describe(programs: dict[str, Path]) -> str:
    """How the sheet names the rmblastn it ran."""
    return tools.origin(programs["rmblastn"])


def environment() -> dict[str, str]:
    """The environment rmblastn needs: ``BLASTMAT`` pointing at the matrix."""
    env = dict(os.environ)
    env["BLASTMAT"] = str(MATRIX.parent)
    return env
