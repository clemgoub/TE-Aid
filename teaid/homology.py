"""Protein homology evidence for panel 5, via BATH.

``bathsearch --fs`` is a frameshift-aware translated pHMM search. That is the
whole reason it replaces v1's ``getorf`` + ``blastp`` for *homology*: an
ORF-finder-then-align approach cannot see a frameshifted or pseudogenised ORF by
construction, and those are exactly the copies that make TE proteins hard to
annotate. The ORF track stays ``getorf``-based and complementary — ORFs show
open frames, this shows homology regardless of frame integrity.

Borrowed from RepeatClassifier's *evidence search*, explicitly not its
classification decision. TE-Aid renders the hits and leaves the verdict alone.
"""

from __future__ import annotations

import hashlib
import shutil
import subprocess
import tempfile
from dataclasses import dataclass
from pathlib import Path

# bathsearch --tblout columns, in order. Two of them are why BATH is here at all:
# 'shifts' counts frameshifts inside the alignment and 'stops' counts in-frame
# stop codons, so a pseudogenised domain is reported *and* marked as such.
_TBL_FIELDS = (
    "hit_id", "target", "target_acc", "query", "query_acc", "hmm_len",
    "hmm_from", "hmm_to", "seq_len", "ali_from", "ali_to", "evalue",
    "score", "bias", "pid", "shifts", "stops", "description",
)
# Without --fs, bathsearch leaves both of those columns out, so a table written
# that way needs its own layout; reading it with the one above turns the first
# words of the description into 'shifts' and 'stops' and every row fails.
_TBL_FIELDS_NO_FS = tuple(f for f in _TBL_FIELDS if f not in ("shifts", "stops"))


def _tblout_layout(text: str) -> tuple[str, ...]:
    """The column layout a --tblout table declares in its own header line."""
    for line in text.splitlines():
        if line.startswith("#") and "target name" in line:
            return _TBL_FIELDS if "shifts" in line.split() else _TBL_FIELDS_NO_FS
    return _TBL_FIELDS


class BathNotFound(RuntimeError):
    pass


@dataclass(slots=True)
class ProteinHit:
    """One translated pHMM hit on the consensus."""

    query: str  # the domain or protein the model came from
    query_accession: str
    start: int  # 0-based half-open, consensus coordinates
    end: int
    strand: str
    evalue: float
    score: float
    identity: float
    hmm_from: int
    hmm_to: int
    hmm_len: int
    frameshifts: int
    stop_codons: int
    # Which tier the model came from, so the sheet can say what kind of evidence
    # a hit is: a conserved domain, or a named element from RepeatPeps.
    source: str = "pfam"
    # The consensus the hit lies on. One bathsearch over many consensus
    # sequences can only be split back into families by this, since the model
    # and the coordinates alone do not say which sequence they belong to.
    target: str = ""
    # Why panel 5 does not draw this hit; empty when it may. Set by
    # select_for_sheet and printed in the hit table's last column, so a curator
    # can tell a hit that lost its region from one held back as weak.
    left_out: str = ""

    @property
    def is_disrupted(self) -> bool:
        """Carries a frameshift or an in-frame stop — a pseudogenised domain.

        Worth surfacing rather than hiding: it is evidence the element was once
        coding, which a copy with an intact ORF and a copy with none do not
        distinguish between.
        """
        return self.frameshifts > 0 or self.stop_codons > 0

    @property
    def display_name(self) -> str:
        """A short label for a lane.

        Tier-1 hits are Pfam domains and already read well (``RVT_1``). Tier-2
        hits are RepeatPeps proteins, whose model name is the whole FASTA header
        (``ACROBAT1_tnp#DNA/PiggyBac``); the class after the ``#`` is redundant
        with the panel and pushes the useful half off the axis.
        """
        return self.query.split("#", 1)[0] or self.query

    @property
    def source_class(self) -> str | None:
        """The class label a RepeatPeps-derived model carries, if any."""
        return self.query.split("#", 1)[1] if "#" in self.query else None

    @property
    def coverage(self) -> float:
        """Fraction of the model the hit spans, 0-1."""
        return (self.hmm_to - self.hmm_from + 1) / self.hmm_len if self.hmm_len else 0.0

    def coordinates_1based(self) -> tuple[int, int]:
        return self.start + 1, self.end


def search(
    sequence: str,
    library,
    name: str = "consensus",
    *,
    evalue: float = 1e-3,
    frameshift_aware: bool = True,
    cpus: int | None = None,
) -> list[ProteinHit]:
    """Run ``bathsearch`` over one consensus and return its hits.

    ``library`` is a :class:`teaid.proteins.Library`.
    """
    if library is None or library.hmm is None:
        return []
    if shutil.which("bathsearch") is None:
        raise BathNotFound(
            "bathsearch not found on PATH; build BATH from "
            "https://github.com/TravisWheelerLab/BATH to draw the protein row"
        )

    with tempfile.TemporaryDirectory(prefix="teaid-bath-") as tmp:
        query = Path(tmp) / "consensus.fa"
        table = Path(tmp) / "hits.tbl"
        query.write_text(f">{name}\n{sequence}\n")

        command = [
            "bathsearch",
            "--tblout", str(table),
            "-o", "/dev/null",
            "-E", str(evalue),
        ]
        if frameshift_aware:
            command.append("--fs")
        if cpus:
            command += ["--cpu", str(cpus)]
        command += [str(library.hmm), str(query)]

        result = subprocess.run(command, capture_output=True, text=True, check=False)
        if result.returncode != 0:
            raise RuntimeError(f"bathsearch failed: {result.stderr.strip()[:400]}")
        text = table.read_text() if table.exists() else ""

    return label_tiers(_parse_tblout(text), library)


def label_tiers(hits: list[ProteinHit], library) -> list[ProteinHit]:
    """Set each bathsearch hit's ``source`` to the tier its model came from.

    ``proteins.build`` concatenates tiers 1 and 2 into one library and
    :func:`search` runs one bathsearch over it, so the --tblout table has no tier
    column. A Pfam model has an accession (``PF00078.33``); a model that
    ``bathbuild`` made from RepeatPeps has none. Every accession-less model in a
    deep library is from RepeatPeps. A ``--proteins`` library records nothing
    about where its models came from, so this function labels its
    accession-less hits ``prebuilt``.
    """
    tiers = getattr(library, "tiers", ())
    if any(t.startswith("deep:") for t in tiers):
        other = "repeatpeps-deep"
    elif any(t.startswith("prebuilt") for t in tiers):
        other = "prebuilt"
    else:
        other = "repeatpeps-gaps"
    for hit in hits:
        hit.source = "pfam" if hit.query_accession.startswith("PF") else other
    return hits


def _parse_tblout(text: str) -> list[ProteinHit]:
    """Hits from a bathsearch --tblout table, in either column layout.

    A table written without --fs has no 'shifts' or 'stops' columns. Its hits get
    frameshifts=0 (the alignment cannot contain one in that mode) and
    stop_codons=0, which in that mode means only that BATH reported none.

    Raises RuntimeError when rows long enough to parse all fail to, rather
    than returning no hits: an empty list is what a clean search with nothing
    to find returns, and a changed layout must not look like that.
    """
    layout = _tblout_layout(text)
    hits: list[ProteinHit] = []
    unreadable = 0
    for line in text.splitlines():
        if not line.strip() or line.startswith("#"):
            continue
        # The final column is a free-text description that may contain spaces,
        # so it takes the remainder. Splitting one field short instead makes the
        # last numeric column swallow it, and every row then fails the parse.
        fields = line.split(None, len(layout) - 1)
        if len(fields) < len(layout) - 1:
            continue
        row = dict(zip(layout, fields))
        try:
            ali_from, ali_to = int(row["ali_from"]), int(row["ali_to"])
            # bathsearch reports a reverse-strand hit with descending
            # coordinates; the interval is normalised and the direction kept.
            strand = "+" if ali_to >= ali_from else "-"
            start, end = (ali_from, ali_to) if strand == "+" else (ali_to, ali_from)
            hits.append(
                ProteinHit(
                    query=row["query"],
                    query_accession=row["query_acc"],
                    start=start - 1,
                    end=end,
                    strand=strand,
                    evalue=float(row["evalue"]),
                    score=float(row["score"]),
                    identity=float(row["pid"]),
                    hmm_from=int(row["hmm_from"]),
                    hmm_to=int(row["hmm_to"]),
                    hmm_len=int(row["hmm_len"]),
                    frameshifts=int(row.get("shifts", 0)),
                    stop_codons=int(row.get("stops", 0)),
                    target=row["target"],
                )
            )
        except (ValueError, KeyError):
            unreadable += 1
    if unreadable and not hits:
        raise RuntimeError(
            f"could not read any of {unreadable} bathsearch --tblout rows; "
            "the column layout may have changed"
        )
    hits.sort(key=lambda h: h.evalue)
    return hits


def repeatpeps_database(repeatpeps: Path, *, scratch: Path) -> Path | None:
    """A blastp database of RepeatPeps, built once and reused.

    Built under the cache, keyed like the protein library on the file's name and
    size, so the ~2 s makeblastdb runs once rather than once per family. Falls
    back to ``scratch`` (rebuilt each call, as before) when the cache cannot be
    written. Returns None when makeblastdb fails.
    """
    from . import proteins

    key = hashlib.sha256(f"{repeatpeps.name}:{repeatpeps.stat().st_size}".encode())
    home = proteins.cache_root() / "repeatpeps-db" / key.hexdigest()[:16]
    prefix, done = home / "peps", home / "peps.done"
    if done.exists():
        return prefix

    def make(out: Path) -> bool:
        made = subprocess.run(
            ["makeblastdb", "-in", str(repeatpeps), "-out", str(out), "-dbtype", "prot"],
            capture_output=True, text=True, check=False,
        )
        return made.returncode == 0

    try:
        with proteins._exclusive(home.parent / f"{home.name}.lock", log=lambda _: None):
            if not done.exists():
                home.mkdir(parents=True, exist_ok=True)
                if not make(prefix):
                    return None
                # makeblastdb writes several files; the stamp says all of them
                # are finished, so a build cut short is redone, never reused.
                done.write_text("ok\n")
        return prefix
    except (OSError, proteins.LibraryError):
        fallback = scratch / "peps"
        return fallback if make(fallback) else None


def search_repeatpeps(
    orfs,
    repeatpeps: Path,
    *,
    evalue: float = 1e-5,
    target: str = "",
) -> list[ProteinHit]:
    """Tier 3: ``blastp`` of ORF peptides against RepeatPeps, as v1 did.

    Cheap (17 MB, no pHMMs) and it answers a different question from tiers 1-2:
    those say *which domain* a region encodes, this says *which named element*
    it most resembles. Only intact ORFs can hit here, by construction — that
    limitation is exactly why the frameshift-aware tiers exist alongside it.

    Peptide coordinates are converted back to the consensus by v1's rule:
    ``consensus = orf_start + 3 * (peptide_position - 1)``.
    """
    if not orfs or repeatpeps is None or not Path(repeatpeps).exists():
        return []
    if shutil.which("blastp") is None or shutil.which("makeblastdb") is None:
        return []

    with tempfile.TemporaryDirectory(prefix="teaid-blastp-") as tmp:
        tmpdir = Path(tmp)
        query = tmpdir / "orfs.faa"
        with query.open("w") as handle:
            for index, orf in enumerate(orfs):
                if orf.peptide:
                    handle.write(f">orf{index}\n{orf.peptide}\n")
        if query.stat().st_size == 0:
            return []

        database = repeatpeps_database(Path(repeatpeps), scratch=tmpdir)
        if database is None:
            return []

        result = subprocess.run(
            ["blastp", "-query", str(query), "-db", str(database), "-evalue", str(evalue),
             "-outfmt", "6 qseqid sseqid pident qstart qend evalue bitscore", "-max_target_seqs", "5"],
            capture_output=True, text=True, check=False,
        )
        if result.returncode != 0:
            return []

    # v1's best-hit-per-ORF rule: highest bitscore wins.
    best: dict[str, list[str]] = {}
    for line in result.stdout.splitlines():
        fields = line.split("\t")
        if len(fields) < 7:
            continue
        current = best.get(fields[0])
        if current is None or float(fields[6]) > float(current[6]):
            best[fields[0]] = fields

    hits: list[ProteinHit] = []
    for key, fields in best.items():
        orf = orfs[int(key[3:])]
        q_start, q_end = int(fields[3]), int(fields[4])
        if orf.strand == "+":
            start = orf.start + 3 * (q_start - 1)
            end = orf.start + 3 * q_end
        else:
            end = orf.end - 3 * (q_start - 1)
            start = orf.end - 3 * q_end
        hits.append(
            ProteinHit(
                query=fields[1],
                query_accession="-",
                start=max(0, min(start, end)),
                end=max(start, end),
                strand=orf.strand,
                evalue=float(fields[5]),
                score=float(fields[6]),
                identity=float(fields[2]),
                hmm_from=q_start,
                hmm_to=q_end,
                hmm_len=max(1, orf.length_aa),
                frameshifts=0,
                stop_codons=0,
                source="repeatpeps-blastp",
                target=target,
            )
        )
    hits.sort(key=lambda h: h.evalue)
    return hits


# Tier 2 is single-sequence pHMMs built from RepeatPeps proteins. The default
# sheet draws one of its hits only at this E-value or better, and lets a Pfam
# domain keep a region against one. On the fly and human families of the
# 2026-10-13 benchmark run, those two rules cut the drawn hits naming the wrong
# order from 105 to 21, and the hits naming the right one rose from 1,522 to
# 1,605. On the Maverick set they did worse (bench/README.md). --weak-hits and
# --deep turn both off.
CONFIDENT_TIER2_EVALUE = 1e-5
_TIER2 = "repeatpeps-gaps"


def apply_coverage_floor(hits, floor: float) -> tuple[list, list]:
    """Split hits into those spanning at least ``floor`` of their model, and the rest.

    E-value alone does not separate a hit covering 8% of a model from one
    covering 80%, and the short ones are what a curator reported as spurious:
    brief tier-2 Maverick hits on LTR elements that survive wherever no strong
    hit overlaps them, since ``best_per_region`` only removes a hit that loses to
    another. ``floor=0`` keeps everything, and is the default: the 2026-10-13
    benchmark run found no floor that met its two conditions on both species
    (bench/README.md).

    Tier 3 is exempt: a blastp hit's coverage is the fraction of its ORF, not of
    a model, so the same floor would mean something else there.
    """
    if floor <= 0:
        return list(hits), []
    kept, dropped = [], []
    for hit in hits:
        exempt = getattr(hit, "source", "pfam") == "repeatpeps-blastp"
        (kept if exempt or hit.coverage >= floor else dropped).append(hit)
    return kept, dropped


def ranking_group(hit) -> str:
    """The group this hit's score is ranked in: ``phmm`` or ``blastp``.

    Every bathsearch hit has a profile-HMM bit score, whatever tier its model is
    from, so :func:`best_per_region` and ``report.homology_lanes`` rank tier-1
    and tier-2 hits against each other. They rank a blastp hit only against
    other blastp hits.
    """
    return "blastp" if getattr(hit, "source", "pfam") == "repeatpeps-blastp" else "phmm"


def best_per_region(
    hits: list[ProteinHit],
    overlap: float = 0.5,
    *,
    per_source: bool = True,
    pfam_first: bool = False,
) -> list[ProteinHit]:
    """Collapse competing hits, keeping the best-scoring per region.

    The rule is RepeatClassifier's: where models compete over the same stretch
    of consensus, the strongest wins. Cited as the source in the docs, and
    borrowed for *evidence selection only* — never for the classification
    decision RepeatClassifier goes on to make.

    **Competition is within a ranking group, not across them** (see
    :func:`ranking_group`). Two reasons, and either alone is sufficient:

    - The scores are not comparable. A ``blastp`` bitscore over a 1,000-residue
      ORF runs into the thousands; a profile-HMM bit score for a 200-position
      domain is of order 100. Ranked together, tier 3 wins every contest by
      construction and every interpretable Pfam domain disappears — which is
      exactly what happened before this was split.
    - They answer different questions. Tiers 1-2 say *which domain* a region
      encodes; tier 3 says *which named element* it most resembles. A region
      showing both is more informative than a region showing whichever number
      happened to be larger.

    With ``pfam_first``, tier-2 hits take only the regions no tier-1 hit
    claims: every Pfam domain is placed before any tier-2 model, whatever
    their scores. A tier-2 model is one protein from one element. On the
    2026-10-13 benchmark run such models outscored an overlapping Pfam domain
    on families of a different order.
    """
    if per_source:
        groups: dict[str, list[ProteinHit]] = {}
        for hit in hits:
            groups.setdefault(ranking_group(hit), []).append(hit)
        merged = [
            h
            for group in groups.values()
            for h in best_per_region(group, overlap, per_source=False, pfam_first=pfam_first)
        ]
        merged.sort(key=lambda h: h.start)
        return merged

    def rank(h):
        second = pfam_first and getattr(h, "source", "pfam") == _TIER2
        return (second, -h.score, h.evalue)

    kept: list[ProteinHit] = []
    for hit in sorted(hits, key=rank):
        if hit.end - hit.start > 0 and not any(_compete(hit, other, overlap) for other in kept):
            kept.append(hit)
    kept.sort(key=lambda h: h.start)
    return kept


def _compete(a, b, overlap: float) -> bool:
    """Whether two hits share at least ``overlap`` of the shorter one."""
    shared = min(a.end, b.end) - max(a.start, b.start)
    return shared > 0 and shared / min(a.end - a.start, b.end - b.start) >= overlap


@dataclass(slots=True)
class Selection:
    """What select_for_sheet decided: the hits to draw, and the rest by reason."""

    drawn: list[ProteinHit]
    weak: list[ProteinHit]
    short: list[ProteinHit]
    collapsed: list[ProteinHit]


def select_for_sheet(
    hits: list[ProteinHit],
    *,
    gate: bool = True,
    floor: float = 0.0,
    overlap: float = 0.5,
) -> Selection:
    """Choose the hits panel 5 may draw, and record why each other hit is left out.

    Three filters, in this order:

    1. With ``gate`` on, a tier-2 hit weaker than ``CONFIDENT_TIER2_EVALUE``
       is left out.
    2. A tier 1-2 hit spanning less than ``floor`` of its model is left out
       (``--min-model-coverage``; 0 keeps everything).
    3. Where hits compete for a region, :func:`best_per_region` keeps one.
       With ``gate`` on, a Pfam domain keeps its region against a tier-2 model.

    Tier 3 passes filters 1 and 2 untouched and competes only with itself in
    filter 3. Every hit left out has the reason in ``left_out``; the hits
    stay in the list the hit table is built from.
    """
    for hit in hits:
        hit.left_out = ""

    weak = [h for h in hits
            if gate and h.source == _TIER2 and h.evalue > CONFIDENT_TIER2_EVALUE]
    for hit in weak:
        hit.left_out = f"tier-2 hit weaker than E {CONFIDENT_TIER2_EVALUE:g}"
    held = {id(h) for h in weak}

    covered, short = apply_coverage_floor([h for h in hits if id(h) not in held], floor)
    for hit in short:
        hit.left_out = f"spans under {floor:.0%} of its model"

    drawn = best_per_region(covered, overlap, pfam_first=gate)
    placed = {id(h) for h in drawn}
    collapsed = [h for h in covered if id(h) not in placed]
    for hit in collapsed:
        rivals = [w for w in drawn
                  if ranking_group(w) == ranking_group(hit) and _compete(hit, w, overlap)]
        if not rivals:
            hit.left_out = "empty interval"
            continue
        winner = max(rivals, key=lambda w: w.score)
        by_rule = gate and hit.source == _TIER2 and all(w.source == "pfam" for w in rivals) \
            and hit.score > winner.score
        hit.left_out = (f"overlaps {winner.display_name}; a Pfam domain keeps the region"
                        if by_rule else f"overlaps {winner.display_name}, which scores higher")
    return Selection(drawn=drawn, weak=weak, short=short, collapsed=collapsed)
