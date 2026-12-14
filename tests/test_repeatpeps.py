"""RepeatPeps.lib, fetched from the root file of Dfam's FamDB."""

from __future__ import annotations

import gzip
import hashlib
import json

import h5py
import pytest

from teaid import proteins, repeatpeps

PEPS = ">p1#DNA/hAT\nMKVLAAGGHH\n>p2#LTR/Gypsy\nMSTRVLLKKA\n"


def root_file(tmp_path, text=PEPS, name="dfam99.0.h5.gz"):
    """A stand-in FamDB root file, gzipped, as Dfam publishes it."""
    plain = tmp_path / "root.h5"
    with h5py.File(plain, "w") as root:
        root.attrs["db_version"] = "9.9"
        root.attrs["db_date"] = "2099-01-01"
        data = root.create_dataset("RepeatPeps", shape=1, dtype=h5py.string_dtype())
        data[:] = text
    packed = tmp_path / name
    packed.write_bytes(gzip.compress(plain.read_bytes()))
    return packed


@pytest.fixture
def dfam(tmp_path, monkeypatch):
    """Serve a FamDB directory listing, a root file and its md5; count downloads."""
    monkeypatch.setenv("TEAID_CACHE", str(tmp_path / "cache"))
    monkeypatch.delenv("TEAID_OFFLINE", raising=False)
    packed = root_file(tmp_path)
    md5 = hashlib.md5(packed.read_bytes()).hexdigest()
    served = {"md5": md5, "downloads": 0}

    def fetch(url, dest=None):
        if url.endswith("/FamDB/"):
            return '<a href="dfam99.0.h5.gz">x</a> <a href="dfam99.curated.hmm.0.h5.gz">y</a>'
        if url.endswith(".md5"):
            return f"{served['md5']}  dfam99.0.h5.gz\n"
        served["downloads"] += 1
        dest.write_bytes(packed.read_bytes())
        return ""

    monkeypatch.setattr(repeatpeps.knowntes, "_fetch", fetch)
    return served


class TestFetch:
    def test_the_dataset_becomes_repeatpeps_lib(self, dfam):
        path = repeatpeps.fetch(log=lambda _: None)
        assert path.read_text() == PEPS
        stamp = json.loads((path.parent / "stamp.json").read_text())
        assert (stamp["release"], stamp["proteins"]) == ("9.9", 2)
        assert repeatpeps.describe() == "RepeatPeps.lib of Dfam 9.9, 2 proteins"
        assert sorted(p.name for p in path.parent.iterdir()) == ["RepeatPeps.lib", "stamp.json"]

    def test_a_cached_copy_is_reused_without_a_download(self, dfam):
        repeatpeps.fetch(log=lambda _: None)
        repeatpeps.fetch(log=lambda _: None)
        assert dfam["downloads"] == 1

    def test_a_file_that_fails_its_md5_keeps_nothing_and_is_not_fetched_again(self, dfam):
        dfam["md5"] = "0" * 32
        with pytest.raises(repeatpeps.Unavailable, match="published md5"):
            repeatpeps.fetch(log=lambda _: None)
        assert repeatpeps.cached() is None
        with pytest.raises(repeatpeps.Unavailable, match="teaid --setup' tries again"):
            repeatpeps.fetch(log=lambda _: None)
        assert dfam["downloads"] == 1
        dfam["md5"] = hashlib.md5(b"").hexdigest()  # still wrong, but setup retries
        repeatpeps.clear_failure()
        with pytest.raises(repeatpeps.Unavailable):
            repeatpeps.fetch(log=lambda _: None)
        assert dfam["downloads"] == 2

    def test_offline_fetches_nothing(self, dfam, monkeypatch):
        monkeypatch.setenv("TEAID_OFFLINE", "1")
        with pytest.raises(repeatpeps.Unavailable, match="TEAID_OFFLINE"):
            repeatpeps.fetch(log=lambda _: None)
        assert dfam["downloads"] == 0


class TestWhichRepeatPeps:
    def test_an_explicit_file_comes_first(self, dfam, tmp_path):
        mine = tmp_path / "mine.lib"
        mine.write_text(PEPS)
        assert proteins.find_repeatpeps(mine, log=lambda _: None) == mine
        assert dfam["downloads"] == 0

    def test_then_teaids_own_copy_fetched_once(self, dfam):
        found = proteins.find_repeatpeps(log=lambda _: None)
        assert found == repeatpeps.cached() and dfam["downloads"] == 1

    def test_then_a_repeatmasker_install(self, dfam, tmp_path, monkeypatch):
        install = tmp_path / "RepeatMasker" / "Libraries" / "RepeatPeps.lib"
        install.parent.mkdir(parents=True)
        install.write_text(PEPS)
        monkeypatch.setattr(proteins, "_REPEATPEPS_GUESSES", (str(install),))
        monkeypatch.setenv("TEAID_OFFLINE", "1")
        assert proteins.find_repeatpeps(log=lambda _: None) == install

    def test_a_failed_fetch_warns_once(self, dfam, monkeypatch):
        dfam["md5"] = "0" * 32
        monkeypatch.setattr(proteins, "_REPEATPEPS_GUESSES", ())
        said = []
        assert proteins.find_repeatpeps(log=said.append) is None
        assert proteins.find_repeatpeps(log=said.append) is None
        warnings = [m for m in said if m.startswith("warning:")]
        assert len(warnings) == 1 and "could not fetch RepeatPeps.lib" in warnings[0]
        assert sum(m.startswith("fetching") for m in said) == 1
