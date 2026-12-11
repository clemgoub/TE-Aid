"""RMBlast, installed by TE-Aid for its own use.

The known-TE row searches a consensus against known TE families with
``rmblastn``, RepeatMasker's version of ``blastn``. It scores with
RepeatMasker's matrices and adjusts scores for low-complexity sequence; plain
``blastn`` does neither.

The RMBlast authors publish pre-built packages at
https://www.repeatmasker.org/rmblast/. TE-Aid pins one release
(``VERSION``), downloads the package for this machine on first use, checks it
against the SHA-256 recorded here, and keeps the two programs it runs under
``~/.teaid/tools/``. A new RMBlast release means a new ``VERSION`` and new
checksums in this file.

Where no package exists for the platform, or with ``TEAID_OFFLINE=1`` set, an
``rmblastn`` already on ``PATH`` is used instead. The scoring matrix ships with
TE-Aid (``data/matrices/comparison.matrix``, from RepeatModeler).

RMBlast reports usage statistics to repeatmasker.org, as BLAST+ does to NCBI:
the program version, some options and the sizes of the database and query,
without sequences. TE-Aid leaves that setting alone;
``BLAST_USAGE_REPORT=false`` in the environment turns it off.
"""

from __future__ import annotations

import hashlib
import os
import platform
import shutil
import subprocess
import tarfile
import tempfile
import urllib.request
from pathlib import Path

VERSION = "2.17.1"
SOURCE = "https://www.repeatmasker.org/rmblast"

# (system, machine) -> (file name, SHA-256, bytes). The page publishes no
# checksums; these are of the packages as downloaded on 2026-11-24.
PACKAGES: dict[tuple[str, str], tuple[str, str, int]] = {
    ("Darwin", "arm64"): (
        "rmblast-2.17.1+-arm64-macosx.tar.gz",
        "90e08da419054d2692aaaac2521d71fd9f0a52c81ad49cc4d53c4adf23239244", 186010727),
    ("Linux", "x86_64"): (
        "rmblast-2.17.1+-x64-linux.tar.gz",
        "9ddf0ffdc01f3dd7bf62bbcb01516757b1e732e54674e81d93a7c143157aa527", 237071592),
}

# The package holds every BLAST+ program, about 30 MB each. TE-Aid runs these
# two and keeps no others, with the package's licence beside them.
PROGRAMS = ("rmblastn", "makeblastdb")
LICENCE = "LICENSE.rmblast"

MATRIX = Path(__file__).parent / "data" / "matrices" / "comparison.matrix"


class Unavailable(RuntimeError):
    """rmblastn cannot be found or installed; the message says what to do."""


def home() -> Path:
    """Where TE-Aid keeps what it installs: ``$TEAID_CACHE``, or ``~/.teaid``."""
    root = os.environ.get("TEAID_CACHE")
    return Path(root).expanduser() if root else Path.home() / ".teaid"


def offline() -> bool:
    """``TEAID_OFFLINE`` set to anything but 0 or empty: download nothing."""
    return os.environ.get("TEAID_OFFLINE", "0") not in ("", "0")


def install_dir() -> Path:
    return home() / "tools" / f"rmblast-{VERSION}"


def installed(program: str = "rmblastn") -> Path | None:
    """TE-Aid's own copy of a program, when the install finished."""
    path = install_dir() / "bin" / program
    return path if (install_dir() / "installed").exists() and path.exists() else None


def package() -> tuple[str, str, int] | None:
    """The package for this machine, or None when the authors build none."""
    return PACKAGES.get((platform.system(), platform.machine()))


def ensure(log=print) -> dict[str, Path]:
    """Paths of ``rmblastn`` and ``makeblastdb``, installing them if need be.

    TE-Aid's own install comes first, so every run uses the pinned release.
    Then a download, when this machine has a package and ``TEAID_OFFLINE`` is
    not set. Then whatever is on ``PATH``. Raises :class:`Unavailable` when
    all three fail.
    """
    own = {p: installed(p) for p in PROGRAMS}
    if all(own.values()):
        return own
    failure = ""
    if package() is None:
        failure = (f"the RMBlast authors publish no package for "
                   f"{platform.system()} {platform.machine()}")
    elif offline():
        failure = "TEAID_OFFLINE is set"
    else:
        try:
            install(log=log)
            return {p: installed(p) for p in PROGRAMS}
        except (OSError, Unavailable) as exc:
            failure = f"installing RMBlast {VERSION} failed: {exc}"
    on_path = {p: shutil.which(p) for p in PROGRAMS}
    if all(on_path.values()):
        return {p: Path(found) for p, found in on_path.items()}
    raise Unavailable(
        f"rmblastn is not available: {failure}, and it is not on PATH. "
        f"Run 'teaid --setup' on a machine with network access, or install RMBlast "
        f"from {SOURCE}/"
    )


def install(log=print, archive: Path | None = None) -> Path:
    """Download the pinned package, verify it, and keep ``PROGRAMS``.

    ``archive`` installs from a package already on disk and downloads nothing;
    the checksum is verified all the same. The programs are extracted beside
    their final place and renamed into it, so an interrupted install leaves no
    half-written directory behind.
    """
    from . import proteins

    chosen = package()
    if chosen is None:
        raise Unavailable(f"no RMBlast package for {platform.system()} {platform.machine()}")
    name, sha256, size = chosen
    target = install_dir()
    with proteins._exclusive(target.parent / f"{target.name}.lock", log=lambda _: None):
        if installed():
            return target
        with tempfile.TemporaryDirectory(prefix="rmblast-", dir=target.parent) as tmp:
            tmp_path = Path(tmp)
            if archive is None:
                archive = tmp_path / name
                log(f"installing RMBlast {VERSION} from {SOURCE}/ "
                    f"({size / 1e6:.0f} MB, once) into {target}")
                _download(f"{SOURCE}/{name}", archive)
            found = _sha256(archive)
            if found != sha256:
                raise Unavailable(
                    f"{name} does not match the recorded checksum "
                    f"(got {found[:16]}..., expected {sha256[:16]}...); nothing was installed")
            staged = tmp_path / "staged" / "bin"
            staged.mkdir(parents=True)
            _extract(archive, staged)
            for program in PROGRAMS:
                (staged / program).chmod(0o755)
            version = subprocess.run([str(staged / "rmblastn"), "-version"],
                                     capture_output=True, text=True, check=False)
            if version.returncode != 0:
                raise Unavailable(f"the installed rmblastn does not run: "
                                  f"{version.stderr.strip()[:200]}")
            if (staged / LICENCE).exists():
                (staged / LICENCE).rename(staged.parent / LICENCE)
            (staged.parent / "installed").write_text(
                f"RMBlast {VERSION}\n{SOURCE}/{name}\nsha256 {sha256}\n")
            if target.exists():
                shutil.rmtree(target)
            staged.parent.rename(target)
    log(f"RMBlast {VERSION} installed")
    return target


def _download(url: str, dest: Path) -> None:
    with urllib.request.urlopen(url, timeout=120) as response, dest.open("wb") as out:
        shutil.copyfileobj(response, out, length=1 << 20)


def _sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1 << 20), b""):
            digest.update(chunk)
    return digest.hexdigest()


def _extract(archive: Path, dest: Path) -> None:
    """Copy ``PROGRAMS`` out of the package, by base name, into ``dest``.

    Each member is read as a file and written under its base name, so a path
    inside the archive cannot place anything outside ``dest``.
    """
    wanted = set(PROGRAMS)
    with tarfile.open(archive) as tar:
        for member in tar:
            base = Path(member.name).name
            program = base in wanted and Path(member.name).parent.name == "bin"
            if member.isfile() and (program or base == LICENCE):
                source = tar.extractfile(member)
                with (dest / base).open("wb") as out:
                    shutil.copyfileobj(source, out, length=1 << 20)
                wanted.discard(base)
    if wanted:
        raise Unavailable(f"the package has no {', '.join(sorted(wanted))}")


def environment() -> dict[str, str]:
    """The environment rmblastn needs: ``BLASTMAT`` pointing at the matrix."""
    env = dict(os.environ)
    env["BLASTMAT"] = str(MATRIX.parent)
    return env


def describe(programs: dict[str, Path]) -> str:
    """How the sheet names the rmblastn it ran."""
    if programs["rmblastn"] == installed("rmblastn"):
        return f"RMBlast {VERSION}"
    return f"rmblastn from PATH ({programs['rmblastn']})"
