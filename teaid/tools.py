"""The programs TE-Aid runs, and where it finds them.

TE-Aid installs the packages listed here itself, each pinned to one release.
It downloads the build for this machine, checks it against the SHA-256 recorded
here, test-runs every program it keeps, and puts them under ``~/.teaid/tools/``
(``$TEAID_CACHE`` replaces ``~/.teaid``).

A program is looked for in this order:

1. TE-Aid's own install of the pinned release.
2. The directory of the Python that runs TE-Aid. In a conda environment, conda
   puts the packages TE-Aid depends on there.
3. A download of the pinned release, unless ``TEAID_OFFLINE`` is set, no build
   exists for this machine, or an earlier install on this machine failed (in
   which case ``teaid --setup`` tries again).
4. ``PATH``.

``teaid --check`` prints where each program was found.
"""

from __future__ import annotations

import hashlib
import os
import platform
import shutil
import subprocess
import sys
import tarfile
import tempfile
import urllib.request
from dataclasses import dataclass, field
from pathlib import Path


@dataclass(frozen=True)
class Package:
    """One upstream release that TE-Aid installs for itself."""

    name: str  # how messages and the sheet name it
    key: str  # its directory under tools/
    version: str
    page: str  # where its authors publish it, for messages
    url: str  # download URL, with {file} for the build's file name
    # (system, machine) -> (file name, SHA-256, bytes)
    builds: dict[tuple[str, str], tuple[str, str, int]] = field(default_factory=dict)
    programs: tuple[str, ...] = ()
    test_args: tuple[str, ...] = ("-version",)  # a quick call that fails if a program cannot run
    licence: str | None = None  # a licence file in the build, kept beside the programs
    in_bin: bool = False  # the programs sit in a bin/ directory of the build


RMBLAST = Package(
    name="RMBlast",
    key="rmblast",
    version="2.17.1",
    page="https://www.repeatmasker.org/rmblast/",
    url="https://www.repeatmasker.org/rmblast/{file}",
    # The page publishes no checksums; these are of the builds as downloaded on
    # 2026-11-24.
    builds={
        ("Darwin", "arm64"): (
            "rmblast-2.17.1+-arm64-macosx.tar.gz",
            "90e08da419054d2692aaaac2521d71fd9f0a52c81ad49cc4d53c4adf23239244", 186010727),
        ("Linux", "x86_64"): (
            "rmblast-2.17.1+-x64-linux.tar.gz",
            "9ddf0ffdc01f3dd7bf62bbcb01516757b1e732e54674e81d93a7c143157aa527", 237071592),
    },
    # The build holds every BLAST+ program, 20 to 30 MB each. TE-Aid runs rmblastn
    # for the known-TE rows, and the others for the dot-plot, the genome route and
    # tier 3.
    programs=("rmblastn", "makeblastdb", "blastn", "blastp", "blastdbcmd"),
    licence="LICENSE.rmblast",
    in_bin=True,
)

BATH = Package(
    name="BATH",
    key="bath",
    version="2.0.0-rc9",
    page="https://github.com/TravisWheelerLab/BATH/releases/tag/v2.0.0-rc9",
    url="https://github.com/TravisWheelerLab/BATH/releases/download/v2.0.0-rc9/{file}",
    # Checksums as GitHub lists them for the release assets.
    builds={
        ("Darwin", "arm64"): (
            "BATH-v2.0.0-rc9.macos-latest.arm64.tar.gz",
            "b0df26577e11c9490c5f721593a789a3eec3e80aa766a48afaa17c01ef15f236", 3508539),
        ("Darwin", "x86_64"): (
            "BATH-v2.0.0-rc9.macos-latest.x64.tar.gz",
            "7d2c0f905492857a5344d04b02c3a6fd148f6c9db271b81e9b169c9dc10755d8", 4657262),
        # The glibc a Linux build needs depends on the machine that compiled it
        # (read from the ELF version tables of the three programs). The x64 build,
        # compiled on Ubuntu 26.04, needs 2.43 for bathsearch's sqrtf; the arm64
        # build, compiled on Ubuntu 24.04, needs 2.38 for fmod. Rocky Linux 9 has
        # 2.34. Where a build does not run, the test run fails and TE-Aid falls
        # back to a bathsearch on PATH.
        ("Linux", "x86_64"): (
            "BATH-v2.0.0-rc9.ubuntu-latest.x64.tar.gz",
            "0a31d58befd6c2bdda389aa869658614621baba3325749a99d0a3e76767b9e72", 5597543),
        ("Linux", "aarch64"): (
            "BATH-v2.0.0-rc9.ubuntu-latest.arm64.tar.gz",
            "07c512732a29a06ddbce0828df250f6606a9aa045a05a0ed2d4a847a80879b4e", 4311780),
    },
    programs=("bathsearch", "bathbuild", "bathconvert"),
    test_args=("-h",),
)

PACKAGES = (RMBLAST, BATH)


class Missing(RuntimeError):
    """A program cannot be found or installed; the message says what to do."""


def _stderr(message: str) -> None:
    print(f"teaid: {message}", file=sys.stderr)


def home() -> Path:
    """Where TE-Aid keeps what it installs: ``$TEAID_CACHE``, or ``~/.teaid``."""
    root = os.environ.get("TEAID_CACHE")
    return Path(root).expanduser() if root else Path.home() / ".teaid"


def offline() -> bool:
    """``TEAID_OFFLINE`` set to anything but 0 or empty: download nothing."""
    return os.environ.get("TEAID_OFFLINE", "0") not in ("", "0")


def package_of(program: str) -> Package | None:
    for package in PACKAGES:
        if program in package.programs:
            return package
    return None


def install_dir(package: Package) -> Path:
    return home() / "tools" / f"{package.key}-{package.version}"


def _failed_marker(package: Package) -> Path:
    return home() / "tools" / f"{package.key}-{package.version}.failed"


def installed(package: Package, program: str) -> Path | None:
    """TE-Aid's own copy of ``program``, when the install of every program finished."""
    target = install_dir(package)
    if not (target / "installed").exists():
        return None
    if not all((target / "bin" / p).exists() for p in package.programs):
        return None
    return target / "bin" / program


def build(package: Package) -> tuple[str, str, int] | None:
    """The build of ``package`` for this machine, or None when its authors make none."""
    return package.builds.get((platform.system(), platform.machine()))


def beside_python(program: str) -> Path | None:
    """``program`` in the directory of the running Python (a conda environment's bin/)."""
    candidate = Path(sys.executable).parent / program
    return candidate if candidate.is_file() and os.access(candidate, os.X_OK) else None


def find(program: str, *, log=_stderr, download: bool = True) -> Path:
    """The path of ``program``, installing its package when that is allowed.

    Raises :class:`Missing` with a message that says what to do.
    """
    package = package_of(program)
    if package is not None:
        own = installed(package, program)
        if own is not None:
            return own
    near = beside_python(program)
    if near is not None:
        return near
    failure = ""
    if package is not None:
        failure = _why_not_downloaded(package)
        if not failure and download:
            try:
                install(package, log=log)
                return installed(package, program)
            except (OSError, Missing) as exc:
                failure = f"installing {package.name} {package.version} failed: {exc}"
                _remember_failure(package, failure)
                log(f"warning: {failure}")
    found = shutil.which(program)
    if found is not None:
        return Path(found)
    raise Missing(_missing_message(program, package, failure))


def _why_not_downloaded(package: Package) -> str:
    if build(package) is None:
        return (f"the {package.name} authors publish no build for "
                f"{platform.system()} {platform.machine()}")
    if offline():
        return "TEAID_OFFLINE is set"
    marker = _failed_marker(package)
    if marker.exists():
        return marker.read_text().strip() + " ('teaid --setup' tries again)"
    return ""


def _remember_failure(package: Package, failure: str) -> None:
    """Record a failed install so that later runs do not download again."""
    try:
        marker = _failed_marker(package)
        marker.parent.mkdir(parents=True, exist_ok=True)
        marker.write_text(failure + "\n")
    except OSError:
        pass


def _missing_message(program: str, package: Package | None, failure: str) -> str:
    if package is None:
        return f"{program} not found on PATH"
    reason = f"{failure}, and it" if failure else "it"
    return (f"{program} is not available: {reason} is not on PATH. Run 'teaid --setup' on a "
            f"machine with network access, or install {package.name} from {package.page}")


def origin(path: Path) -> str:
    """How the sheet and ``teaid --check`` name the copy of a program TE-Aid ran."""
    for package in PACKAGES:
        if path.parent == install_dir(package) / "bin":
            return f"{package.name} {package.version}"
    if path.parent == Path(sys.executable).parent:
        return f"{path.name} from TE-Aid's environment ({path})"
    return f"{path.name} from PATH ({path})"


def install(package: Package, log=_stderr, archive: Path | None = None) -> Path:
    """Download the pinned build of ``package``, verify it, and keep its programs.

    ``archive`` installs from a build already on disk and downloads nothing;
    the checksum is verified all the same. The programs are staged beside their
    final place, test-run, and renamed into it, so an interrupted or failed
    install leaves no half-written directory behind.
    """
    from . import proteins

    chosen = build(package)
    if chosen is None:
        raise Missing(f"no {package.name} build for {platform.system()} {platform.machine()}")
    name, sha256, size = chosen
    target = install_dir(package)
    target.parent.mkdir(parents=True, exist_ok=True)
    with proteins._exclusive(target.parent / f"{target.name}.lock", log=lambda _: None):
        if installed(package, package.programs[0]):
            return target
        with tempfile.TemporaryDirectory(prefix=f"{package.key}-", dir=target.parent) as tmp:
            tmp_path = Path(tmp)
            if archive is None:
                archive = tmp_path / name
                log(f"installing {package.name} {package.version} from {package.page} "
                    f"({size / 1e6:.0f} MB, once) into {target}")
                _download(package.url.format(file=name), archive)
            found = _sha256(archive)
            if found != sha256:
                raise Missing(
                    f"{name} does not match the recorded checksum "
                    f"(got {found[:16]}..., expected {sha256[:16]}...); nothing was installed")
            staged = tmp_path / "staged" / "bin"
            staged.mkdir(parents=True)
            _extract(package, archive, staged)
            for program in package.programs:
                (staged / program).chmod(0o755)
                _test_run(staged / program, package.test_args)
            if package.licence and (staged / package.licence).exists():
                (staged / package.licence).rename(staged.parent / package.licence)
            (staged.parent / "installed").write_text(
                f"{package.name} {package.version}\n{package.url.format(file=name)}\n"
                f"sha256 {sha256}\n")
            if target.exists():
                shutil.rmtree(target)
            staged.parent.rename(target)
    _failed_marker(package).unlink(missing_ok=True)
    log(f"{package.name} {package.version} installed")
    return target


def _test_run(program: Path, args: tuple[str, ...]) -> None:
    """Raise :class:`Missing` when ``program`` does not run on this machine.

    A Linux build linked against a newer C library than this machine's fails
    here, with the loader's message.
    """
    try:
        result = subprocess.run([str(program), *args], capture_output=True, text=True,
                                check=False, timeout=60)
    except OSError as exc:
        raise Missing(f"the downloaded {program.name} does not run: {exc}") from exc
    if result.returncode != 0:
        message = (result.stderr or result.stdout).strip()[:300]
        raise Missing(f"the downloaded {program.name} does not run: {message}")


def _download(url: str, dest: Path) -> None:
    with urllib.request.urlopen(url, timeout=120) as response, dest.open("wb") as out:
        shutil.copyfileobj(response, out, length=1 << 20)


def _sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1 << 20), b""):
            digest.update(chunk)
    return digest.hexdigest()


def _extract(package: Package, archive: Path, dest: Path) -> None:
    """Copy the programs and the licence out of the build, by base name, into ``dest``.

    Each member is read as a file and written under its base name, so a path
    inside the archive cannot place anything outside ``dest``.
    """
    wanted = set(package.programs)
    with tarfile.open(archive) as tar:
        for member in tar:
            base = Path(member.name).name
            in_place = not package.in_bin or Path(member.name).parent.name == "bin"
            program = base in wanted and in_place
            if member.isfile() and (program or base == package.licence):
                source = tar.extractfile(member)
                with (dest / base).open("wb") as out:
                    shutil.copyfileobj(source, out, length=1 << 20)
                wanted.discard(base)
    if wanted:
        raise Missing(f"the {package.name} build has no {', '.join(sorted(wanted))}")


def clear_failures() -> None:
    """Forget failed installs, so that the next lookup downloads again."""
    for package in PACKAGES:
        _failed_marker(package).unlink(missing_ok=True)


def report() -> list[tuple[str, str, bool]]:
    """(program, where it is, usable) for every program TE-Aid runs, downloading nothing.

    A program that the next run would install counts as usable.
    """
    rows = []
    for program in PROGRAMS:
        try:
            rows.append((program, origin(find(program, download=False)), True))
        except Missing as exc:
            package = package_of(program)
            if package is not None and not _why_not_downloaded(package):
                rows.append((program, f"not installed yet: 'teaid --setup', or the first run "
                                      f"that needs it, installs {package.name} "
                                      f"{package.version}", True))
            else:
                rows.append((program, f"missing: {exc}", False))
    return rows


# Every program TE-Aid runs, in the order teaid --check lists them.
PROGRAMS = ("blastn", "makeblastdb", "blastdbcmd", "blastp", "rmblastn",
            "bathsearch", "bathbuild", "bathconvert")
