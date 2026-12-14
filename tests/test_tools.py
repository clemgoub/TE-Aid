"""Where TE-Aid finds the programs it runs, and how it installs them."""

from __future__ import annotations

import hashlib
import io
import re
import tarfile
from pathlib import Path

import pytest

from teaid import cli, tools


def archive(tmp_path, programs=("alpha", "beta"), prefix="pkg-9.9.9", body=None,
            licence="LICENSE.pkg"):
    """A stand-in build whose programs are shell scripts."""
    path = tmp_path / "pkg-9.9.9-test.tar.gz"
    with tarfile.open(path, "w:gz") as tar:
        def add(name, text):
            data = text.encode()
            info = tarfile.TarInfo(name)
            info.size, info.mode = len(data), 0o755
            tar.addfile(info, io.BytesIO(data))

        for program in programs:
            add(f"{prefix}/bin/{program}", body or f"#!/bin/sh\necho '{program}: 9.9.9'\n")
        add(f"{prefix}/bin/unwanted", "#!/bin/sh\n")
        if licence:
            add(f"{prefix}/{licence}", "licence text\n")
    return path, hashlib.sha256(path.read_bytes()).hexdigest()


def serve(monkeypatch, path, sha):
    """Make ``path`` this machine's build, at checksum ``sha``, and its download."""
    monkeypatch.setattr(tools, "build", lambda p: (path.name, sha, path.stat().st_size))
    monkeypatch.setattr(tools, "_download", lambda url, dest: dest.write_bytes(path.read_bytes()))


@pytest.fixture
def fake(tmp_path, monkeypatch):
    """A package of two programs, served from a stand-in build."""
    monkeypatch.setenv("TEAID_CACHE", str(tmp_path / "cache"))
    monkeypatch.delenv("TEAID_OFFLINE", raising=False)
    monkeypatch.setattr(tools.shutil, "which", lambda program: None)
    package = tools.Package(name="Pkg", key="pkg", version="9.9.9", page="https://example.org/",
                            url="https://example.org/{file}", programs=("alpha", "beta"),
                            licence="LICENSE.pkg", in_bin=True)
    monkeypatch.setattr(tools, "PACKAGES", (package,))
    serve(monkeypatch, *archive(tmp_path))
    return package


class TestInstall:
    def test_only_the_programs_and_the_licence_are_kept(self, fake):
        target = tools.install(fake, log=lambda _: None)
        assert sorted(p.name for p in (target / "bin").iterdir()) == ["alpha", "beta"]
        assert (target / "LICENSE.pkg").exists()
        assert tools.find("beta", log=lambda _: None) == target / "bin" / "beta"
        assert tools.origin(target / "bin" / "beta") == "Pkg 9.9.9"

    def test_the_first_lookup_installs_the_package(self, fake):
        found = tools.find("alpha", log=lambda _: None)
        assert found == tools.install_dir(fake) / "bin" / "alpha"

    def test_a_build_that_fails_its_checksum_installs_nothing(self, fake, tmp_path, monkeypatch):
        path, _ = archive(tmp_path)
        serve(monkeypatch, path, "0" * 64)
        with pytest.raises(tools.Missing, match="checksum"):
            tools.install(fake, log=lambda _: None)
        assert tools.installed(fake, "alpha") is None and not tools.install_dir(fake).exists()

    def test_a_build_missing_a_program_installs_nothing(self, fake, tmp_path, monkeypatch):
        serve(monkeypatch, *archive(tmp_path, programs=("alpha",)))
        with pytest.raises(tools.Missing, match="beta"):
            tools.install(fake, log=lambda _: None)
        assert tools.installed(fake, "alpha") is None

    def test_a_path_inside_the_archive_cannot_escape_the_install(self, fake, tmp_path, monkeypatch):
        serve(monkeypatch, *archive(tmp_path, prefix="../../outside"))
        target = tools.install(fake, log=lambda _: None)
        assert (target / "bin" / "alpha").exists()
        assert not (tmp_path / "outside").exists()

    def test_an_install_missing_a_program_does_not_count(self, fake):
        target = tools.install(fake, log=lambda _: None)
        (target / "bin" / "beta").unlink()
        assert tools.installed(fake, "alpha") is None


class TestABuildThatDoesNotRun:
    """A Linux build linked against a newer C library than the machine's fails
    when run. TE-Aid must then download it once, not on every run."""

    @pytest.fixture
    def broken(self, fake, tmp_path, monkeypatch):
        serve(monkeypatch, *archive(tmp_path, body="#!/bin/sh\necho 'GLIBC_2.43 not found' >&2\nexit 1\n"))
        return fake

    def test_it_installs_nothing_and_says_why(self, broken):
        with pytest.raises(tools.Missing, match="does not run: GLIBC_2.43 not found"):
            tools.install(broken, log=lambda _: None)
        assert not tools.install_dir(broken).exists()

    def test_later_lookups_do_not_download_again(self, broken, monkeypatch):
        with pytest.raises(tools.Missing):
            tools.find("alpha", log=lambda _: None)
        monkeypatch.setattr(tools, "_download", lambda *a: pytest.fail("downloaded again"))
        with pytest.raises(tools.Missing, match="teaid --setup' tries again"):
            tools.find("alpha", log=lambda _: None)

    def test_a_program_on_path_still_serves(self, broken, monkeypatch):
        monkeypatch.setattr(tools.shutil, "which", lambda program: f"/usr/bin/{program}")
        assert tools.find("alpha", log=lambda _: None) == Path("/usr/bin/alpha")

    def test_setup_tries_again(self, broken, tmp_path, monkeypatch):
        with pytest.raises(tools.Missing):
            tools.find("alpha", log=lambda _: None)
        serve(monkeypatch, *archive(tmp_path))
        tools.clear_failures()
        assert tools.find("alpha", log=lambda _: None).parent == tools.install_dir(broken) / "bin"


class TestLookupOrder:
    def test_offline_falls_back_to_path_and_otherwise_says_what_to_do(self, fake, monkeypatch):
        monkeypatch.setenv("TEAID_OFFLINE", "1")
        monkeypatch.setattr(tools.shutil, "which", lambda program: f"/usr/bin/{program}")
        found = tools.find("alpha", log=lambda _: None)
        assert found == Path("/usr/bin/alpha")
        assert tools.origin(found) == "alpha from PATH (/usr/bin/alpha)"
        monkeypatch.setattr(tools.shutil, "which", lambda program: None)
        with pytest.raises(tools.Missing, match="TEAID_OFFLINE is set.*teaid --setup"):
            tools.find("alpha", log=lambda _: None)

    def test_a_conda_environment_comes_before_a_download(self, fake, tmp_path, monkeypatch):
        bin_dir = tmp_path / "env" / "bin"
        bin_dir.mkdir(parents=True)
        (bin_dir / "alpha").write_text("#!/bin/sh\n")
        (bin_dir / "alpha").chmod(0o755)
        monkeypatch.setattr(tools.sys, "executable", str(bin_dir / "python"))
        monkeypatch.setattr(tools, "_download", lambda *a: pytest.fail("downloaded"))
        found = tools.find("alpha", log=lambda _: None)
        assert found == bin_dir / "alpha"
        assert tools.origin(found).startswith("alpha from TE-Aid's environment")

    def test_a_machine_without_a_build_uses_path(self, fake, monkeypatch):
        monkeypatch.setattr(tools, "build", lambda p: None)
        with pytest.raises(tools.Missing, match="publish no build for"):
            tools.find("alpha", log=lambda _: None)

    def test_a_program_of_no_package_comes_from_path(self, monkeypatch):
        monkeypatch.setattr(tools.shutil, "which", lambda program: None)
        with pytest.raises(tools.Missing, match="gamma not found on PATH"):
            tools.find("gamma", log=lambda _: None)


class TestCheck:
    def test_check_downloads_nothing_and_names_what_the_next_run_installs(
            self, fake, monkeypatch, capsys):
        monkeypatch.setattr(tools, "PROGRAMS", ("alpha", "gamma"))
        monkeypatch.setattr(tools, "_download", lambda *a: pytest.fail("downloaded"))
        assert cli.main(["--check"]) == cli.EXIT_NO_INPUT
        out = capsys.readouterr().out
        assert re.search(r"alpha +not installed yet: .*installs Pkg 9\.9\.9", out)
        assert re.search(r"gamma +missing: gamma not found on PATH", out)

    def test_check_passes_when_every_program_is_found(self, fake, monkeypatch, capsys):
        monkeypatch.setattr(tools, "PROGRAMS", ("alpha",))
        tools.install(fake, log=lambda _: None)
        assert cli.main(["--check"]) == cli.EXIT_OK
        assert "alpha  Pkg 9.9.9" in capsys.readouterr().out


class TestRecordedBuilds:
    def test_rmblast_builds_are_the_ones_its_page_lists(self):
        for name, sha, size in tools.RMBLAST.builds.values():
            assert name.startswith(f"rmblast-{tools.RMBLAST.version}+-")
            assert len(sha) == 64 and size > 1e8

    def test_bath_builds_are_the_release_assets(self):
        assert set(tools.BATH.builds) == {("Darwin", "arm64"), ("Darwin", "x86_64"),
                                          ("Linux", "x86_64"), ("Linux", "aarch64")}
        for name, sha, size in tools.BATH.builds.values():
            assert name.startswith(f"BATH-v{tools.BATH.version}.")
            assert len(sha) == 64 and 1e6 < size < 1e7
            assert tools.BATH.url.format(file=name).endswith(f"/v{tools.BATH.version}/{name}")

    def test_every_program_teaid_runs_is_checked(self):
        for package in tools.PACKAGES:
            assert set(package.programs) <= set(tools.PROGRAMS)
