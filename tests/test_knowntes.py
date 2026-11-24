"""The known-TE rows: RMBlast's install, the Dfam library, the search, and the sheet.

Nothing here downloads or runs the real rmblastn: tests/conftest.py sets
TEAID_OFFLINE, and each test that needs a program fakes it.
"""

from __future__ import annotations

import hashlib
import io
import json
import tarfile
from pathlib import Path

import pytest

import numpy as np

from teaid import cli, knowntes, report, rmblast, tables, theme
from teaid.knowntes import KnownTEHit
from teaid.records import Copy, DivergenceKind, Insertion


def make_data(**overrides) -> report.SheetData:
    copy = Copy(chrom="chr1", start=0, end=900, strand="+", family="fam", divergence=5.0,
                divergence_kind=DivergenceKind.CONSENSUS, consensus_start=0, consensus_end=900)
    insertions = [Insertion([copy])]
    base = dict(family="fam", consensus_length=1000, insertions=insertions,
                full_length=insertions, coverage=np.ones(1000, dtype=np.int64))
    base.update(overrides)
    return report.SheetData(**base)

EMBL = """\
CC   Dfam - A database of transposable element (TE) sequence alignments and HMMs
CC   Release: Dfam_4.0
CC   Date   : 2026-05-22
ID   DF000000001; SV 4; linear; DNA; STD; UNC; 20 BP.
NM   MIR
XX
KW   SINE/MIR.
CC   RepeatMasker Annotations:
CC        Type: SINE
CC        SubType: MIR
CC        Species: Mammalia
XX
SQ   Sequence 20 BP; 5 A; 5 C; 5 G; 5 T; 0 other;
     acagtatagc atagtggtta                                              20
//
ID   DF000000002; SV 1; linear; DNA; STD; UNC; 10 BP.
NM   ALR
CC   RepeatMasker Annotations:
CC        Type: Satellite
CC        SubType:
SQ   Sequence 10 BP;
     aattccggaa                                                         10
//
"""


def hit(name="L1HS", label="LINE/L1", start=0, end=1000, score=5000.0, **more):
    base = dict(name=name, class_label=label, start=start, end=end, strand="+", score=score,
                divergence=2.5, te_start=1, te_end=end - start, te_length=6000)
    base.update(more)
    return KnownTEHit(**base)


class TestDfamRecords:
    def test_each_record_gives_accession_name_class_and_sequence(self):
        records = list(knowntes.parse_embl(EMBL.splitlines()))
        assert records == [
            ("DF000000001", "MIR", "SINE/MIR", "acagtatagcatagtggtta"),
            ("DF000000002", "ALR", "Satellite", "aattccggaa"),
        ]

    def test_the_header_names_the_release(self):
        assert knowntes._release(EMBL.splitlines()) == ("4.0", "2026-05-22")


class TestParseHits:
    ROWS = ("2589\t27.9\t1332\t3650\tplus\tGypsy-177_DR-I#LTR/Gypsy\t1208\t3556\t3790\n"
            "1077\t24.8\t4778\t5661\tminus\tBEL-65_DRe-I#LTR/Pao\t6323\t5437\t6502\n")

    def test_coordinates_strand_name_and_class(self):
        first, second = knowntes.parse_hits(self.ROWS)
        assert (first.name, first.class_label, first.start, first.end, first.strand) == (
            "Gypsy-177_DR-I", "LTR/Gypsy", 1331, 3650, "+")
        assert (first.score, first.divergence) == (2589.0, 27.9)
        assert first.te_coverage == pytest.approx((3556 - 1208 + 1) / 3790)
        # A reverse hit comes with its subject coordinates descending.
        assert (second.strand, second.te_start, second.te_end) == ("-", 5437, 6323)

    def test_no_rows_is_no_hits(self):
        assert knowntes.parse_hits("") == []

    def test_rows_that_cannot_be_read_are_an_error_not_an_empty_result(self):
        with pytest.raises(RuntimeError, match="column layout"):
            knowntes.parse_hits("not\ta\ttable\n")


class TestSelection:
    def test_the_strongest_hit_takes_its_region_and_the_other_says_why(self):
        strong, weak = hit(score=5000), hit(name="L1PA2", start=50, end=900, score=4000)
        assert knowntes.select_for_sheet([weak, strong]) == [strong]
        assert weak.left_out == "overlaps L1HS, which scores higher"

    def test_hits_on_different_regions_are_all_drawn_in_consensus_order(self):
        late, early = hit(name="b", start=3000, end=4000), hit(name="a", start=0, end=900, score=10)
        assert knowntes.select_for_sheet([late, early]) == [early, late]

    def test_the_panel_draws_a_limited_number(self):
        hits = [hit(name=f"f{i}", start=i * 2000, end=i * 2000 + 1000, score=9000 - i)
                for i in range(knowntes.MAX_DRAWN + 2)]
        drawn = knowntes.select_for_sheet(hits)
        assert len(drawn) == knowntes.MAX_DRAWN
        assert hits[-1].left_out == (f"beyond the {knowntes.MAX_DRAWN} strongest hits "
                                     "the panel draws")

    def test_families_are_counted_once_per_class(self):
        hits = [hit(), hit(start=2000, end=2500), hit(name="AluY", label="SINE/Alu")]
        assert knowntes.families_by_class(hits) == [("LINE/L1", 1), ("SINE/Alu", 1)]


class TestSearch:
    def test_the_command_is_repeatclassifiers_search(self, tmp_path, monkeypatch):
        seen = {}

        def fake_run(command, **kwargs):
            seen["command"], seen["env"] = command, kwargs["env"]
            return type("Done", (), {"returncode": 0, "stdout": TestParseHits.ROWS, "stderr": ""})()

        monkeypatch.setattr(knowntes.subprocess, "run", fake_run)
        library = knowntes.Library(db=tmp_path / "lib.fa", label="mine", families=2)
        hits = knowntes.search("ACGT" * 50, library, {"rmblastn": Path("/opt/rmblastn")}, cpus=3)
        command = " ".join(seen["command"])
        assert len(hits) == 2
        for setting in ("-min_raw_gapped_score 250", "-gapopen 20 -gapextend 5", "-word_size 7",
                        "-complexity_adjust", "-dust no", "-matrix comparison.matrix",
                        "-xdrop_ungap 500 -xdrop_gap_final 250 -xdrop_gap 125",
                        "-num_threads 3"):
            assert setting in command
        # rmblastn finds the matrix through BLASTMAT; TE-Aid ships the file.
        assert Path(seen["env"]["BLASTMAT"], "comparison.matrix").exists()

    def test_a_failed_search_is_an_error(self, tmp_path, monkeypatch):
        failed = type("Done", (), {"returncode": 1, "stdout": "", "stderr": "BLAST Database error"})()
        monkeypatch.setattr(knowntes.subprocess, "run", lambda *a, **k: failed)
        library = knowntes.Library(db=tmp_path / "lib.fa", label="mine", families=2)
        with pytest.raises(RuntimeError, match="rmblastn failed"):
            knowntes.search("ACGT", library, {"rmblastn": Path("/opt/rmblastn")})


class TestLibrary:
    def test_a_cached_dfam_library_is_used_without_the_network(self, tmp_path, monkeypatch):
        monkeypatch.setenv("TEAID_CACHE", str(tmp_path))
        home = knowntes.dfam_dir()
        home.mkdir(parents=True)
        (home / "stamp.json").write_text(json.dumps({"release": "4.0", "families": 30646}))
        monkeypatch.setattr(knowntes, "_fetch", lambda *a, **k: pytest.fail("fetched"))
        library = knowntes.build(programs={})
        assert (library.label, library.families) == ("Dfam 4.0 curated families", 30646)
        assert library.db == home / "curated.fa"

    def test_offline_with_nothing_cached_says_what_to_do(self, tmp_path, monkeypatch):
        monkeypatch.setenv("TEAID_CACHE", str(tmp_path))
        with pytest.raises(knowntes.LibraryError, match="teaid --setup"):
            knowntes.build(programs={})

    def test_the_dfam_library_is_built_from_the_release_and_its_md5_checked(
            self, tmp_path, monkeypatch):
        import gzip

        monkeypatch.setenv("TEAID_CACHE", str(tmp_path))
        monkeypatch.setenv("TEAID_OFFLINE", "0")
        archive = gzip.compress(EMBL.encode())
        name = "Dfam-curated_only-1.embl.gz"

        def fake_fetch(url, dest=None):
            if url.endswith("/"):
                return f'<a href="{name}">{name}</a> <a href="{name}.md5">{name}.md5</a>'
            if url.endswith(".md5"):
                return f"{hashlib.md5(archive).hexdigest()}  {name}\n"
            dest.write_bytes(archive)
            return ""

        made = []
        monkeypatch.setattr(knowntes, "_fetch", fake_fetch)
        monkeypatch.setattr(knowntes, "_makeblastdb", lambda programs, fasta: made.append(fasta.name))
        library = knowntes.build(programs={}, log=lambda _: None)
        assert (library.label, library.families) == ("Dfam 4.0 curated families", 2)
        assert made == ["curated.fa"]
        fasta = (knowntes.dfam_dir() / "curated.fa").read_text()
        assert fasta.startswith(">MIR#SINE/MIR DF000000001\nacagtatagcatagtggtta\n")
        assert ">ALR#Satellite DF000000002" in fasta

    def test_a_file_that_fails_its_md5_builds_nothing(self, tmp_path, monkeypatch):
        monkeypatch.setenv("TEAID_CACHE", str(tmp_path))
        monkeypatch.setenv("TEAID_OFFLINE", "0")
        name = "Dfam-curated_only-1.embl.gz"

        def fake_fetch(url, dest=None):
            if url.endswith("/"):
                return name
            if url.endswith(".md5"):
                return "0" * 32 + f"  {name}\n"
            dest.write_bytes(b"not the file")
            return ""

        monkeypatch.setattr(knowntes, "_fetch", fake_fetch)
        with pytest.raises(knowntes.LibraryError, match="md5"):
            knowntes.build(programs={}, log=lambda _: None)
        assert not knowntes.dfam_dir().exists()

    def test_a_users_library_is_copied_and_indexed_once(self, tmp_path, monkeypatch):
        monkeypatch.setenv("TEAID_CACHE", str(tmp_path / "cache"))
        mine = tmp_path / "mine.fa"
        mine.write_text(">famA#LINE/L1\nACGT\n>famB#DNA/hAT\nACGT\n")
        made = []
        monkeypatch.setattr(knowntes, "_makeblastdb", lambda programs, fasta: made.append(fasta))
        first = knowntes.build(programs={}, fasta=mine)
        second = knowntes.build(programs={}, fasta=mine)
        assert (first.label, first.families) == ("mine.fa", 2)
        assert first.db == second.db and len(made) == 1


def package(tmp_path, programs=("rmblastn", "makeblastdb"), prefix="rmblast-9.9.9"):
    """A stand-in RMBlast package whose programs are shell scripts."""
    path = tmp_path / "rmblast-9.9.9+-test.tar.gz"
    with tarfile.open(path, "w:gz") as tar:
        def add(name, text):
            data = text.encode()
            info = tarfile.TarInfo(name)
            info.size, info.mode = len(data), 0o755
            tar.addfile(info, io.BytesIO(data))

        for program in programs:
            add(f"{prefix}/bin/{program}", f"#!/bin/sh\necho '{program}: 9.9.9+'\n")
        add(f"{prefix}/bin/blastp", "#!/bin/sh\n")
        add(f"{prefix}/LICENSE.rmblast", "Open Software License v2.1\n")
    return path, hashlib.sha256(path.read_bytes()).hexdigest()


class TestRMBlastInstall:
    @pytest.fixture
    def pinned(self, tmp_path, monkeypatch):
        """This machine's package is the stand-in, at its true checksum."""
        monkeypatch.setenv("TEAID_CACHE", str(tmp_path / "cache"))
        archive, sha = package(tmp_path)
        monkeypatch.setattr(rmblast, "package", lambda: (archive.name, sha, archive.stat().st_size))
        return archive

    def test_only_the_two_programs_and_the_licence_are_kept(self, pinned):
        target = rmblast.install(log=lambda _: None, archive=pinned)
        assert sorted(p.name for p in (target / "bin").iterdir()) == ["makeblastdb", "rmblastn"]
        assert (target / "LICENSE.rmblast").exists()
        assert rmblast.installed("rmblastn") == target / "bin" / "rmblastn"
        assert rmblast.ensure(log=lambda _: None)["makeblastdb"] == target / "bin" / "makeblastdb"

    def test_a_package_that_fails_its_checksum_installs_nothing(self, pinned, monkeypatch):
        monkeypatch.setattr(rmblast, "package", lambda: (pinned.name, "0" * 64, 1))
        with pytest.raises(rmblast.Unavailable, match="checksum"):
            rmblast.install(log=lambda _: None, archive=pinned)
        assert rmblast.installed() is None and not rmblast.install_dir().exists()

    def test_a_package_missing_a_program_installs_nothing(self, tmp_path, monkeypatch):
        monkeypatch.setenv("TEAID_CACHE", str(tmp_path / "cache"))
        archive, sha = package(tmp_path, programs=("rmblastn",))
        monkeypatch.setattr(rmblast, "package", lambda: (archive.name, sha, 1))
        with pytest.raises(rmblast.Unavailable, match="makeblastdb"):
            rmblast.install(log=lambda _: None, archive=archive)
        assert rmblast.installed() is None

    def test_a_path_inside_the_archive_cannot_escape_the_install(self, tmp_path, monkeypatch):
        monkeypatch.setenv("TEAID_CACHE", str(tmp_path / "cache"))
        archive, sha = package(tmp_path, prefix="../../outside")
        monkeypatch.setattr(rmblast, "package", lambda: (archive.name, sha, 1))
        target = rmblast.install(log=lambda _: None, archive=archive)
        assert (target / "bin" / "rmblastn").exists()
        assert not (tmp_path / "outside").exists()

    def test_offline_falls_back_to_path_and_otherwise_says_what_to_do(self, tmp_path, monkeypatch):
        monkeypatch.setenv("TEAID_CACHE", str(tmp_path / "cache"))
        monkeypatch.setattr(rmblast.shutil, "which", lambda program: f"/usr/bin/{program}")
        found = rmblast.ensure(log=lambda _: None)
        assert found["rmblastn"] == Path("/usr/bin/rmblastn")
        assert rmblast.describe(found) == "rmblastn from PATH (/usr/bin/rmblastn)"
        monkeypatch.setattr(rmblast.shutil, "which", lambda program: None)
        with pytest.raises(rmblast.Unavailable, match="TEAID_OFFLINE is set.*teaid --setup"):
            rmblast.ensure(log=lambda _: None)

    def test_the_recorded_packages_are_the_ones_the_rmblast_page_lists(self):
        for name, sha, size in rmblast.PACKAGES.values():
            assert name.startswith(f"rmblast-{rmblast.VERSION}+-") and len(sha) == 64 and size > 1e8


class TestSheet:
    def _known(self):
        return [hit(name="Gypsy-109_INT_AstCal", label="LTR/Gypsy", start=56, end=193, score=335),
                hit(name="Gypsy-177_DR-I", label="LTR/Gypsy", start=1331, end=3650, score=2589),
                hit(name="BEL-65_DRe-I", label="LTR/Pao", start=4777, end=5661, score=1077,
                    strand="-")]

    def test_the_panel_exists_for_known_tes_alone_and_its_title_says_so(self):
        known = self._known()
        fig = report.build_figure(
            make_data(consensus_length=11593, known_tes=known, known_tes_all=known), theme.LIGHT)
        titles = [a.text for a in fig.layout.annotations]
        assert any(t.startswith("5 · ORFs, protein homology and known TEs") for t in titles)
        assert "known TEs" in fig.layout.yaxis5.ticktext
        names = next(t for t in fig.data if (t.meta or {}).get("teaidKnownTEName"))
        assert set(names.text) == {h.name for h in known}

    def test_a_short_hit_near_the_start_takes_its_names_width_in_its_row(self):
        """The 137 bp hit is a few pixels wide and its name is twenty
        characters, so the hit beside it goes on another row, and the name
        starts with the bar because centred it would cross the axis."""
        close = [hit(name="Gypsy-109_INT_AstCal", start=56, end=193),
                 hit(name="Gypsy-109_INT_AstCal", start=605, end=726)]
        lanes = report._known_te_lanes(close, 11593)
        assert len(lanes) == 2
        assert lanes[0][0][1:] == (56, "top right")

    def test_rows_carry_the_homogenised_class_and_the_reason(self):
        drawn, beaten = hit(), hit(name="L1PA2", start=10, end=900, score=10)
        beaten.left_out = "overlaps L1HS, which scores higher"
        rows = report.known_te_rows(make_data(known_tes=[drawn], known_tes_all=[drawn, beaten]))
        assert [r["name"] for r in rows] == ["L1HS", "L1PA2"]          # strongest first
        assert (rows[0]["class"], rows[0]["wicker"], rows[0]["start"], rows[0]["drawn"]) == (
            "LINE/L1", "RIL", 1, "yes")
        assert rows[0]["lineage"].endswith("LINE;Group-1;L1")
        assert (rows[1]["drawn"], rows[1]["reason"]) == ("no", "overlaps L1HS, which scores higher")

    def test_the_sheet_lists_the_hits_and_how_they_spread_over_classes(self, tmp_path):
        known = self._known()
        data = make_data(consensus_length=11593, known_tes=known[:2], known_tes_all=known,
                         known_library="Dfam 4.0 curated families")
        path = tmp_path / "sheet.html"
        report.write_html(report.build_figure(data, theme.LIGHT), path, data, theme.LIGHT)
        html = path.read_text()
        assert "3 known-TE hits in Dfam 4.0 curated families — 2 drawn; 3 families hit: " in html
        assert "LTR/Gypsy · RLG 2, LTR/Pao · RLB 1" in html
        assert "teaid-known-download" in html and "fam.known_te_hits.tsv" in html

    def test_the_table_file_is_written_whenever_the_search_ran(self, tmp_path):
        searched = make_data(known_library="Dfam 4.0 curated families")
        names = [p.name for p in tables.write(searched, tmp_path, "fam")]
        assert "fam.known_te_hits.tsv" in names
        assert (tmp_path / "fam.known_te_hits.tsv").read_text().split("\n")[0].startswith(
            "consensus\tname\tclass\twicker\tlineage\tstart\tend\tstrand\tscore")
        skipped = [p.name for p in tables.write(make_data(), tmp_path, "other")]
        assert "other.known_te_hits.tsv" not in skipped


class TestCommandLine:
    @pytest.fixture
    def sheet(self, tmp_path, monkeypatch):
        from teaid import orfs

        fasta = tmp_path / "families.fa"
        fasta.write_text(">fam1#LTR/Gypsy\n" + "ACGTTGCA" * 40 + "\n")
        annot = tmp_path / "fam.out"
        annot.write_text(
            " 1000  5.0 0.0 0.0 chr1 1000 1319 (5000) + fam1 LTR/Gypsy 1 320 (0) 1\n")
        monkeypatch.setattr(orfs, "find_orfs", lambda *a, **k: [])
        seen = {}
        original = report.build_figure

        def keep(data, theme_):
            seen["data"] = data
            return original(data, theme_)

        monkeypatch.setattr(report, "build_figure", keep)

        def draw(*extra):
            code = cli.main(["--annot", str(annot), "-c", str(fasta), "-n", "fam1",
                             "-o", str(tmp_path), "--no-dotplot", "--no-homology", *extra])
            assert code == cli.EXIT_OK
            return seen["data"]

        return draw

    def test_without_rmblastn_the_sheet_is_drawn_and_says_why_the_rows_are_missing(self, sheet):
        data = sheet()
        assert data.known_tes == []
        assert any(n.startswith("known-TE rows skipped: rmblastn is not available")
                   for n in data.notes)

    def test_the_rows_can_be_turned_off(self, sheet):
        assert not any("known-TE" in n for n in sheet("--no-known-tes").notes)

    def test_hits_reach_the_sheet_with_their_library_named(self, sheet, tmp_path, monkeypatch):
        library = knowntes.Library(db=tmp_path / "x", label="Dfam 4.0 curated families",
                                   families=2)
        programs = {"rmblastn": Path("/usr/bin/rmblastn"), "makeblastdb": Path("/usr/bin/m")}
        monkeypatch.setattr(cli, "_known_te_library", lambda args, log: (programs, library))
        found = [hit(end=300), hit(name="L1PA2", start=10, end=290, score=10)]
        monkeypatch.setattr(knowntes, "search", lambda *a, **k: found)
        data = sheet()
        assert [h.name for h in data.known_tes] == ["L1HS"] and len(data.known_tes_all) == 2
        assert data.known_library == "Dfam 4.0 curated families"
        assert any("known TEs <b>Dfam 4.0 curated families</b>" in s for s in data.sources)
        assert any(n.startswith("1 further known-TE hit not drawn") for n in data.notes)

    def test_setup_installs_and_builds_without_an_input(self, tmp_path, monkeypatch, capsys):
        from teaid import proteins

        library = knowntes.Library(db=tmp_path / "x", label="Dfam 4.0 curated families",
                                   families=30646)
        programs = {"rmblastn": Path("/usr/bin/rmblastn"), "makeblastdb": Path("/usr/bin/m")}
        monkeypatch.setattr(cli, "_known_te_library", lambda args, log: (programs, library))
        monkeypatch.setattr(proteins, "build", lambda **k: proteins.Library(
            hmm=tmp_path / "p", repeatpeps=None, tiers=("pfam:130",)))
        assert cli.main(["--setup"]) == cli.EXIT_OK
        out = capsys.readouterr().out
        assert "known TEs: Dfam 4.0 curated families, 30,646 families" in out
        assert "proteins: pfam:130" in out

    def test_setup_reports_what_it_could_not_install(self, tmp_path, monkeypatch, capsys):
        from teaid import proteins

        monkeypatch.setenv("TEAID_CACHE", str(tmp_path))
        monkeypatch.setattr(rmblast.shutil, "which", lambda program: None)
        monkeypatch.setattr(proteins, "build", lambda **k: proteins.Library(
            hmm=tmp_path / "p", repeatpeps=None, tiers=("pfam:130",)))
        assert cli.main(["--setup"]) == cli.EXIT_NO_INPUT
        assert "known-TE rows will be skipped" in capsys.readouterr().err
