"""RepeatPeps.lib, fetched from Dfam.

RepeatMasker 4.2.4 no longer ships RepeatPeps.lib. Its RepeatProteinMask
takes the library from the root file of Dfam's FamDB (``famdb.py
repeat_peps``). That file stores it as one string in the dataset
``RepeatPeps``. TE-Aid does the same. It downloads the root file of the current Dfam release (``dfam40.0.h5.gz``
for Dfam 4.0, 61 MB), checks it against the md5 Dfam publishes beside it,
unpacks it (448 MB for Dfam 4.0), reads the dataset with h5py, keeps
RepeatPeps.lib (18 MB) under ``~/.teaid/repeatpeps/`` and deletes the rest.

As with Dfam's curated families (see :mod:`teaid.knowntes`), TE-Aid does not
replace a cached copy on its own: a new Dfam release changes nothing until
``teaid --setup --rebuild-proteins`` fetches it again.
"""

from __future__ import annotations

import datetime
import gzip
import json
import re
import shutil
import tempfile
from pathlib import Path

from . import knowntes, tools

FAMDB = f"{knowntes.RELEASE}/FamDB"
# The root partition of a release: dfam40.0.h5.gz for Dfam 4.0.
_ROOT = re.compile(r"dfam\d+\.0\.h5\.gz")
DATASET = "RepeatPeps"


class Unavailable(RuntimeError):
    """RepeatPeps.lib could not be fetched; the message says why."""


def directory() -> Path:
    return tools.home() / "repeatpeps"


def cached() -> Path | None:
    """TE-Aid's copy of RepeatPeps.lib, when a fetch finished."""
    library = directory() / "RepeatPeps.lib"
    return library if (directory() / "stamp.json").exists() and library.exists() else None


def release() -> str:
    """The Dfam release TE-Aid's copy came from, or "" when there is none."""
    stamp = directory() / "stamp.json"
    return json.loads(stamp.read_text())["release"] if stamp.exists() else ""


def describe() -> str:
    """Where TE-Aid's copy came from, for the sheet and ``teaid --setup``."""
    stamp = directory() / "stamp.json"
    if not stamp.exists():
        return ""
    info = json.loads(stamp.read_text())
    return f"RepeatPeps.lib of Dfam {info['release']}, {info['proteins']:,} proteins"


def _failed_marker() -> Path:
    return directory().parent / "repeatpeps.failed"


def clear_failure() -> None:
    _failed_marker().unlink(missing_ok=True)


def fetch(*, force: bool = False, log=tools._stderr, archive: Path | None = None) -> Path:
    """RepeatPeps.lib from the current Dfam release, fetched once and then reused.

    With ``archive``, TE-Aid reads a root file already on disk and downloads
    only its published md5. Raises :class:`Unavailable` with the reason. A failed
    fetch is recorded, and later calls do not download again until
    ``teaid --setup`` clears the record.
    """
    from . import proteins

    present = cached()
    if present is not None and not force:
        return present
    if tools.offline():
        raise Unavailable("TEAID_OFFLINE is set")
    if _failed_marker().exists() and not force:
        raise Unavailable(_failed_marker().read_text().strip()
                          + " ('teaid --setup' tries again)")
    target = directory()
    target.parent.mkdir(parents=True, exist_ok=True)
    try:
        with proteins._exclusive(target.parent / "repeatpeps.lock", log=lambda _: None):
            present = cached()
            if present is not None and not force:
                return present
            return _fetch_root(target, log, archive)
    except (OSError, ImportError, KeyError, ValueError, proteins.LibraryError,
            knowntes.LibraryError, Unavailable) as exc:
        reason = f"could not fetch RepeatPeps.lib from {FAMDB}/: {exc}"
        try:
            _failed_marker().write_text(reason + "\n")
        except OSError:
            pass
        raise Unavailable(reason) from exc


def _fetch_root(target: Path, log, archive: Path | None) -> Path:
    import h5py

    if archive is None:
        names = sorted(set(_ROOT.findall(knowntes._fetch(f"{FAMDB}/"))))
        if len(names) != 1:
            raise Unavailable(f"expected one FamDB root file at {FAMDB}/, found {len(names)}")
        name = names[0]
    else:
        name = archive.name
    with tempfile.TemporaryDirectory(prefix="repeatpeps-", dir=target.parent) as tmp:
        tmp_path = Path(tmp)
        if archive is None:
            archive = tmp_path / name
            log(f"fetching RepeatPeps.lib from Dfam's {FAMDB}/{name} (61 MB for Dfam 4.0, "
                f"once; needs about 500 MB of temporary space)")
            knowntes._fetch(f"{FAMDB}/{name}", archive)
        expected = knowntes._fetch(f"{FAMDB}/{name}.md5").split()[0]
        found = knowntes._md5(archive)
        if found != expected:
            raise Unavailable(f"{name} does not match its published md5")
        unpacked = tmp_path / name.removesuffix(".gz")
        with gzip.open(archive, "rb") as source, unpacked.open("wb") as out:
            shutil.copyfileobj(source, out, length=1 << 20)
        with h5py.File(unpacked, "r") as root:
            release = str(root.attrs.get("db_version", "unknown"))
            date = str(root.attrs.get("db_date", ""))
            text = root[DATASET][0]
        text = text.decode("utf-8", errors="strict") if isinstance(text, bytes) else str(text)
        proteins = text.count("\n>") + text.startswith(">")
        if not proteins:
            raise Unavailable(f"the {DATASET} dataset of {name} holds no protein")
        staged = tmp_path / "repeatpeps"
        staged.mkdir()
        (staged / "RepeatPeps.lib").write_text(text)
        (staged / "stamp.json").write_text(json.dumps({
            "release": release, "date": date, "proteins": proteins,
            "source": f"{FAMDB}/{name}", "md5": {name: found},
            "fetched": datetime.date.today().isoformat()}, indent=1) + "\n")
        if target.exists():
            shutil.rmtree(target)
        staged.rename(target)
    clear_failure()
    log(f"Dfam {release}: RepeatPeps.lib with {proteins:,} proteins ready")
    return target / "RepeatPeps.lib"
