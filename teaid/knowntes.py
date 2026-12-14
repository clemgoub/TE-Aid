"""Known TEs along the consensus: an ``rmblastn`` search against curated families.

Panel 5's protein rows say which domains a consensus encodes. This row says
which known TE families its DNA resembles, and where along it. A non-coding
element (a SINE, a MITE, a solo LTR) has no protein hit to show, and this row is
then the only homology evidence on the sheet.

The search is the one RepeatClassifier runs against known consensi, with its
settings (:data:`SEARCH`), and nothing after it: RepeatClassifier goes on to sum
the scores per class and name a winner, and TE-Aid draws the hits and leaves
that to the curator. One step is missing here: RepeatClassifier masks simple
repeats in the query with TRF and RepeatMasker before it searches, and TE-Aid
does not.

The library is the curated families of the current Dfam release, fetched once
from dfam.org and cached (:func:`build`). ``--known-tes FILE`` searches a FASTA
library with RepeatMasker-style headers (``name#Class/Family``) instead.
"""

from __future__ import annotations

import datetime
import gzip
import hashlib
import json
import re
import shutil
import subprocess
import tempfile
import urllib.request
from collections import Counter
from dataclasses import dataclass
from pathlib import Path

from . import rmblast, tools

RELEASE = "https://www.dfam.org/releases/current/families"
_EMBL = re.compile(r"Dfam-curated_only-\d+\.embl\.gz")

# RepeatClassifier's search against known consensi, as RepeatMasker's
# NCBIBlastSearchEngine renders it for rmblastn: minimum score 250, gap
# initiation -25 and extension -5 (rmblastn takes the opening penalty net of
# one extension, 20), word size 7, complexity-adjusted scores, no dust filter,
# and x-drops derived from the minimum score (2x, 1x and 1/2x).
SEARCH = (
    "-num_alignments", "9999999",
    "-gapopen", "20", "-gapextend", "5",
    "-complexity_adjust",
    "-word_size", "7",
    "-xdrop_ungap", "500", "-xdrop_gap_final", "250", "-xdrop_gap", "125",
    "-min_raw_gapped_score", "250", "-dust", "no",
    "-matrix", rmblast.MATRIX.name,
)
_FIELDS = ("score", "perc_sub", "qstart", "qend", "sstrand", "sseqid", "sstart", "send", "slen")

# Hits panel 5 draws. A consensus of a large family hits hundreds of related
# entries over the same stretch; one hit per region reads, and the table
# under the sheet lists the others.
MAX_DRAWN = 6
OVERLAP = 0.5


class LibraryError(RuntimeError):
    """The known-TE library cannot be fetched or built; the message says why."""


@dataclass(slots=True)
class Library:
    db: Path  # the BLAST database prefix
    label: str  # how the sheet names it: "Dfam 4.0 curated families"
    families: int


@dataclass(slots=True)
class KnownTEHit:
    """One rmblastn alignment between the consensus and a known family."""

    name: str  # the known family, e.g. L1HS
    class_label: str  # its class as the library writes it, e.g. LINE/L1
    start: int  # 0-based half-open, consensus coordinates
    end: int
    strand: str  # the known family's orientation along the consensus
    score: float  # complexity-adjusted alignment score
    divergence: float  # percent substitutions
    te_start: int  # 1-based, on the known family's consensus
    te_end: int
    te_length: int
    # Why panel 5 does not draw this hit; empty when it does.
    left_out: str = ""

    @property
    def te_coverage(self) -> float:
        """Fraction of the known family's consensus the alignment spans, 0-1."""
        return (self.te_end - self.te_start + 1) / self.te_length if self.te_length else 0.0

    def coordinates_1based(self) -> tuple[int, int]:
        return self.start + 1, self.end


# ---------------------------------------------------------------- the library


def parse_embl(lines):
    """(accession, name, class label, sequence) for each record of a Dfam EMBL file.

    The class is the record's RepeatMasker ``Type`` and ``SubType``, joined as
    RepeatMasker joins them: ``LINE/L1``, or ``Satellite`` when there is no
    subtype.
    """
    accession = name = kind = sub = ""
    sequence: list[str] = []
    in_sequence = False
    for line in lines:
        if line.startswith("//"):
            if accession and sequence:
                yield accession, name or accession, f"{kind}/{sub}" if sub else kind, "".join(sequence)
            accession = name = kind = sub = ""
            sequence, in_sequence = [], False
        elif in_sequence:
            sequence.append(re.sub(r"[^A-Za-z]", "", line))
        elif line.startswith("ID "):
            accession = line.split()[1].rstrip(";")
        elif line.startswith("NM "):
            name = line.split(None, 1)[1].strip()
        elif line.startswith("CC") and "SubType:" in line:
            sub = line.split("SubType:", 1)[1].strip()
        elif line.startswith("CC") and "Type:" in line:
            kind = line.split("Type:", 1)[1].strip()
        elif line.startswith("SQ "):
            in_sequence = True


def _release(lines) -> tuple[str, str]:
    """(release, date) from the header of a Dfam EMBL file."""
    release = date = ""
    for line in lines:
        if line.startswith("ID "):
            break
        if "Release:" in line:
            release = line.split("Release:", 1)[1].strip().removeprefix("Dfam_")
        elif re.search(r"Date\s*:", line):
            date = line.split(":", 1)[1].strip()
    return release, date


def _fetch(url: str, dest: Path | None = None) -> str:
    with urllib.request.urlopen(url, timeout=120) as response:
        if dest is None:
            return response.read().decode("utf-8", "replace")
        with dest.open("wb") as out:
            shutil.copyfileobj(response, out, length=1 << 20)
    return ""


def _md5(path: Path) -> str:
    digest = hashlib.md5()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1 << 20), b""):
            digest.update(chunk)
    return digest.hexdigest()


def _makeblastdb(programs: dict, fasta: Path) -> None:
    # Database version 4, as RepeatClassifier builds it: rmblastn then reports
    # the FASTA identifier (name#Class/Family) as the subject, unparsed.
    made = subprocess.run(
        [str(programs["makeblastdb"]), "-dbtype", "nucl", "-in", str(fasta), "-out", str(fasta),
         "-blastdb_version", "4"],
        capture_output=True, text=True, check=False)
    if made.returncode != 0:
        raise LibraryError(f"makeblastdb failed: {made.stderr.strip()[:300]}")


def dfam_dir() -> Path:
    return tools.home() / "known-tes" / "dfam"


def _cached_dfam() -> Library | None:
    stamp = dfam_dir() / "stamp.json"
    if not stamp.exists():
        return None
    info = json.loads(stamp.read_text())
    return Library(db=dfam_dir() / "curated.fa",
                   label=f"Dfam {info['release']} curated families", families=info["families"])


def build(*, programs: dict, fasta: str | Path | None = None, force: bool = False,
          log=print) -> Library:
    """The library to search, built on first use and reused afterwards.

    With ``fasta``, a BLAST database of that file, kept in the cache under a key
    made of its name and size. Without it, the curated families of the current
    Dfam release: the cached copy when there is one, and otherwise (or with
    ``force``) a fresh download. A cached copy is never refreshed behind the
    user's back, so a run does not depend on the network or change with a new
    Dfam release until ``--rebuild-known-tes`` asks for it.
    """
    from . import proteins

    if fasta is not None:
        return _build_custom(Path(fasta), programs)
    cached = _cached_dfam()
    if cached is not None and not force:
        return cached
    if tools.offline():
        if cached is not None:
            return cached
        raise LibraryError("no known-TE library is cached and TEAID_OFFLINE is set; run "
                           "'teaid --setup' with network access, or pass --known-tes FILE")
    try:
        with proteins._exclusive(dfam_dir().parent / "dfam.lock", log=lambda _: None):
            cached = _cached_dfam()
            if cached is not None and not force:
                return cached
            return _build_dfam(programs, log)
    except (OSError, proteins.LibraryError) as exc:
        if cached is not None:
            log(f"warning: could not refresh the Dfam library ({exc}); using the cached one")
            return cached
        raise LibraryError(f"could not fetch Dfam's curated families: {exc}") from exc


def _build_dfam(programs: dict, log) -> Library:
    target = dfam_dir()
    target.parent.mkdir(parents=True, exist_ok=True)
    names = sorted(set(_EMBL.findall(_fetch(f"{RELEASE}/"))))
    if not names:
        raise LibraryError(f"no Dfam-curated_only EMBL file is listed at {RELEASE}/")
    with tempfile.TemporaryDirectory(prefix="dfam-", dir=target.parent) as tmp:
        staged = Path(tmp) / "dfam"
        staged.mkdir()
        fasta = staged / "curated.fa"
        release = date = ""
        families = 0
        checksums = {}
        log(f"fetching Dfam's curated families from {RELEASE}/ (once)")
        with fasta.open("w") as out:
            for name in names:
                archive = Path(tmp) / name
                _fetch(f"{RELEASE}/{name}", archive)
                expected = _fetch(f"{RELEASE}/{name}.md5").split()[0]
                checksums[name] = _md5(archive)
                if checksums[name] != expected:
                    raise LibraryError(f"{name} does not match its published md5")
                with gzip.open(archive, "rt", encoding="utf-8", errors="replace") as handle:
                    found = _release(handle)
                release, date = release or found[0], date or found[1]
                with gzip.open(archive, "rt", encoding="utf-8", errors="replace") as handle:
                    for accession, family, label, sequence in parse_embl(handle):
                        out.write(f">{family}#{label or 'Unknown'} {accession}\n{sequence}\n")
                        families += 1
                archive.unlink()
        if not families:
            raise LibraryError("the Dfam EMBL file held no family")
        _makeblastdb(programs, fasta)
        (staged / "stamp.json").write_text(json.dumps({
            "release": release or "unknown", "date": date, "families": families,
            "md5": checksums, "source": RELEASE,
            "built": datetime.date.today().isoformat()}, indent=1) + "\n")
        if target.exists():
            shutil.rmtree(target)
        staged.rename(target)
    log(f"Dfam {release}: {families:,} curated families ready for rmblastn")
    return _cached_dfam()


def _build_custom(fasta: Path, programs: dict) -> Library:
    from . import proteins

    if not fasta.exists():
        raise LibraryError(f"known-TE library not found: {fasta}")
    key = hashlib.sha256(f"{fasta.resolve()}:{fasta.stat().st_size}".encode()).hexdigest()[:16]
    home = tools.home() / "known-tes" / f"custom-{key}"
    copy, done = home / "library.fa", home / "done"
    try:
        with proteins._exclusive(home.parent / f"{home.name}.lock", log=lambda _: None):
            if not done.exists():
                home.mkdir(parents=True, exist_ok=True)
                shutil.copyfile(fasta, copy)
                _makeblastdb(programs, copy)
                families = sum(1 for line in copy.open() if line.startswith(">"))
                done.write_text(f"{families}\n")
    except (OSError, proteins.LibraryError) as exc:
        raise LibraryError(f"could not build a database of {fasta.name}: {exc}") from exc
    return Library(db=copy, label=fasta.name, families=int(done.read_text().split()[0]))


# ----------------------------------------------------------------- the search


def search(sequence: str, library: Library, programs: dict, *,
           cpus: int | None = None) -> list[KnownTEHit]:
    """Every rmblastn alignment of ``sequence`` against the library, best first."""
    with tempfile.TemporaryDirectory(prefix="teaid-rmblastn-") as tmp:
        query = Path(tmp) / "consensus.fa"
        query.write_text(f">consensus\n{sequence}\n")
        command = [str(programs["rmblastn"]), "-db", str(library.db), "-query", str(query),
                   *SEARCH, "-num_threads", str(cpus or 2),
                   "-outfmt", "6 " + " ".join(_FIELDS)]
        result = subprocess.run(command, capture_output=True, text=True, check=False,
                                env=rmblast.environment())
    if result.returncode != 0:
        raise RuntimeError(f"rmblastn failed: {result.stderr.strip()[:400]}")
    return parse_hits(result.stdout)


def parse_hits(text: str) -> list[KnownTEHit]:
    """Hits from rmblastn's tabular output, in the column order of ``_FIELDS``.

    Raises RuntimeError when rows are present and none can be read: an empty
    list is what a search with nothing to find returns, and a changed layout
    must not look like that.
    """
    hits: list[KnownTEHit] = []
    unreadable = 0
    for line in text.splitlines():
        if not line.strip() or line.startswith("#"):
            continue
        row = dict(zip(_FIELDS, line.rstrip("\n").split("\t")))
        try:
            q_start, q_end = sorted((int(row["qstart"]), int(row["qend"])))
            s_start, s_end = sorted((int(row["sstart"]), int(row["send"])))
            name, _, label = row["sseqid"].partition("#")
            hits.append(KnownTEHit(
                name=name.removeprefix("lcl|"), class_label=label, start=q_start - 1, end=q_end,
                strand="-" if row["sstrand"].startswith("minus") else "+",
                score=float(row["score"]), divergence=float(row["perc_sub"]),
                te_start=s_start, te_end=s_end, te_length=int(row["slen"])))
        except (KeyError, ValueError):
            unreadable += 1
    if unreadable and not hits:
        raise RuntimeError(f"could not read any of {unreadable} rmblastn rows; "
                           "the column layout may have changed")
    hits.sort(key=lambda h: (-h.score, h.start))
    return hits


def select_for_sheet(hits: list[KnownTEHit], limit: int = MAX_DRAWN) -> list[KnownTEHit]:
    """The hits panel 5 draws; each other hit gets the reason in ``left_out``.

    The strongest hit takes its region, and a hit sharing half of the shorter
    one with a hit already placed is left out. The first ``limit`` placed are
    drawn. No class is preferred over another.
    """
    placed: list[KnownTEHit] = []
    for hit in sorted(hits, key=lambda h: (-h.score, h.start)):
        hit.left_out = ""
        rival = next((p for p in placed if _compete(hit, p)), None)
        if rival is not None:
            hit.left_out = f"overlaps {rival.name}, which scores higher"
        elif len(placed) >= limit:
            hit.left_out = f"beyond the {limit} strongest hits the panel draws"
        else:
            placed.append(hit)
    placed.sort(key=lambda h: h.start)
    return placed


def _compete(a: KnownTEHit, b: KnownTEHit) -> bool:
    shared = min(a.end, b.end) - max(a.start, b.start)
    return shared > 0 and shared / min(a.end - a.start, b.end - b.start) >= OVERLAP


def families_by_class(hits: list[KnownTEHit]) -> list[tuple[str, int]]:
    """How many distinct known families were hit, per class, most frequent first.

    A count of what the search returned, with no weighting by score: it tells
    the curator how the hits spread across classes and names no winner.
    """
    classes = {}
    for hit in hits:
        classes.setdefault(hit.name, hit.class_label or "Unknown")
    return Counter(classes.values()).most_common()
