"""Tests for the protein-homology layer: BATH output, hit selection, class check."""

from __future__ import annotations

from pathlib import Path

import pytest

from teaid import classcheck, homology, proteins
from teaid.homology import ProteinHit

# Real bathsearch --tblout output: PF00078 (RVT_1) against ltr-1_family-26.
# Row 2 is on the reverse strand, which bathsearch reports with descending
# alignment coordinates rather than a strand column.
TBLOUT = """\
# hit ID  target name         accession  query name           accession   hmm len  hmm from    hmm to   seq len  ali from    ali to    E-value  score  bias   PID  shifts  stops  description of target
#------- ------------------- ---------- -------------------- ---------- --------- --------- --------- --------- --------- ---------  --------- ------ ----- ----- ------- ------ ---------------------
       1 ltr-1_family-26      -          RVT_1                PF00078.33      200         1       200      11593      1350      1826   7.7e-40  127.0   0.0 27.00       0      0 -
       2 ltr-1_family-26      -          RVT_1                PF00078.33      200        57       179      11593      7611      7243     3e-08   23.8   0.0 17.69       2      1 -
#
# Program:         bathsearch
"""

# Real bathsearch --tblout output *without* --fs: PF00078 against ltr-1_family-22.
# BATH leaves out the 'shifts' and 'stops' columns in this mode, and the
# description here has spaces in it, as RepeatModeler headers do.
TBLOUT_NO_FS = """\
# hit ID  target name            accession  query name           accession   hmm len  hmm from    hmm to   seq len  ali from    ali to    E-value  score  bias   PID  description of target
#------- -------------------    ---------- -------------------- ---------- --------- --------- --------- --------- --------- ---------  --------- ------ ----- ----- ---------------------
       1 ltr-1_family-22#LTR/Pao -          RVT_1                PF00078.33      200        57       179       6543      3315      3683   1.6e-08   23.9   0.0 17.69 [ Type=INT, Final Multiple Alignment Size = 4 ]
       2 ltr-1_family-22#LTR/Pao -          RVT_1                PF00078.33      200        19        57       6543      4821      4961      0.54   -0.7   0.1 17.02 [ Type=INT, Final Multiple Alignment Size = 4 ]
"""


def hit(**over) -> ProteinHit:
    base = dict(
        query="RVT_1", query_accession="PF00078.33", start=0, end=300, strand="+",
        evalue=1e-20, score=100.0, identity=30.0, hmm_from=1, hmm_to=200,
        hmm_len=200, frameshifts=0, stop_codons=0,
    )
    base.update(over)
    return ProteinHit(**base)


class TestTbloutParsing:
    def test_reads_every_data_row(self):
        assert len(homology._parse_tblout(TBLOUT)) == 2

    def test_coordinates_convert_to_half_open(self):
        first = homology._parse_tblout(TBLOUT)[0]
        assert (first.start, first.end) == (1349, 1826)
        assert first.coordinates_1based() == (1350, 1826)

    def test_descending_coordinates_mean_the_reverse_strand(self):
        """bathsearch has no strand column; direction is in the coordinate order."""
        second = homology._parse_tblout(TBLOUT)[1]
        assert second.strand == "-"
        assert second.start < second.end, "the interval is normalised ascending"
        assert (second.start, second.end) == (7242, 7611)

    def test_frameshifts_and_stops_are_carried(self):
        """The whole reason the search is BATH: a disrupted domain is reported
        *and* marked, where an ORF-finder-then-align search sees nothing."""
        intact, disrupted = homology._parse_tblout(TBLOUT)
        assert intact.frameshifts == 0 and intact.stop_codons == 0
        assert intact.is_disrupted is False
        assert disrupted.frameshifts == 2 and disrupted.stop_codons == 1
        assert disrupted.is_disrupted is True

    def test_each_hit_names_the_consensus_it_lies_on(self):
        """The prerequisite for one bathsearch over many families: without it the
        hits cannot be split back apart."""
        assert {h.target for h in homology._parse_tblout(TBLOUT)} == {"ltr-1_family-26"}
        assert homology._parse_tblout(TBLOUT_NO_FS)[0].target == "ltr-1_family-22#LTR/Pao"

    def test_hits_are_sorted_by_evalue(self):
        parsed = homology._parse_tblout(TBLOUT)
        assert parsed[0].evalue < parsed[1].evalue

    def test_model_coverage(self):
        first = homology._parse_tblout(TBLOUT)[0]
        assert first.coverage == pytest.approx(1.0)

    def test_comments_and_short_rows_are_skipped(self):
        assert homology._parse_tblout("# only a comment\n\nbroken row\n") == []

    def test_a_table_written_without_fs_is_read(self):
        """Read with the --fs layout, the description lands in 'shifts' and
        'stops' and every row fails, so a no-fs search looked like no hits."""
        parsed = homology._parse_tblout(TBLOUT_NO_FS)
        assert len(parsed) == 2
        assert (parsed[0].start, parsed[0].end) == (3314, 3683)
        assert parsed[0].evalue == pytest.approx(1.6e-08)
        assert parsed[0].frameshifts == 0 and parsed[0].stop_codons == 0

    def test_a_table_whose_rows_all_fail_is_an_error_not_an_empty_result(self):
        broken = TBLOUT.replace("7.7e-40", "x").replace("3e-08", "y")
        with pytest.raises(RuntimeError, match="column layout"):
            homology._parse_tblout(broken)


class TestBestPerRegion:
    def test_keeps_the_strongest_of_competing_hits(self):
        """RepeatClassifier's rule, borrowed for evidence selection only."""
        strong = hit(query="strong", score=200.0, start=0, end=300)
        weak = hit(query="weak", score=50.0, start=50, end=280)
        kept = homology.best_per_region([weak, strong])
        assert [h.query for h in kept] == ["strong"]

    def test_keeps_hits_that_do_not_overlap(self):
        a = hit(query="a", start=0, end=200)
        b = hit(query="b", start=400, end=600)
        assert len(homology.best_per_region([a, b])) == 2

    def test_slight_overlap_is_not_competition(self):
        a = hit(query="a", start=0, end=300, score=200.0)
        b = hit(query="b", start=280, end=600, score=100.0)
        assert len(homology.best_per_region([a, b])) == 2

    def test_result_is_ordered_along_the_consensus(self):
        kept = homology.best_per_region(
            [hit(query="late", start=800, end=900), hit(query="early", start=0, end=100)]
        )
        assert [h.query for h in kept] == ["early", "late"]

    def test_no_library_means_no_hits_rather_than_an_error(self):
        assert homology.search("ACGT", None) == []


class TestClassCheck:
    def test_class_i_seed_with_class_i_evidence_does_not_flag(self):
        tp = "Interspersed_Repeat;Transposable_Element;Class_I_Retrotransposition;Retrotransposon"
        result = classcheck.check(tp, [hit(query_accession="PF00078")])
        assert result.expected == "I"
        assert result.disagrees is False

    def test_class_ii_seed_with_only_class_i_evidence_flags(self):
        """The example from the brief: TP says a DNA transposon, the only
        protein hit is a reverse transcriptase."""
        tp = "Interspersed_Repeat;Transposable_Element;Class_II_DNA_Transposition;Transposase;hAT"
        result = classcheck.check(tp, [hit(query_accession="PF00078")])
        assert result.expected == "II"
        assert result.disagrees is True
        assert "Class II" in result.detail and "Class I" in result.detail

    def test_no_tp_never_flags(self):
        assert classcheck.check(None, [hit(query_accession="PF00078")]).disagrees is False

    def test_no_hits_never_flags(self):
        tp = "Interspersed_Repeat;Transposable_Element;Class_II_DNA_Transposition"
        result = classcheck.check(tp, [])
        assert result.disagrees is False
        assert "no protein hit" in result.detail

    def test_an_unclassifiable_tp_never_flags(self):
        assert classcheck.check("Interspersed_Repeat;Unknown",
                                [hit(query_accession="PF00078")]).disagrees is False

    def test_domesticated_domains_never_drive_a_contradiction(self):
        """A domesticated gag says TE ancestry, not how a live element moves."""
        tp = "Interspersed_Repeat;Transposable_Element;Class_II_DNA_Transposition"
        # PF03732 is the PEG10 capsid domain, te_order 'domesticated'.
        assert classcheck.check(tp, [hit(query_accession="PF03732")]).disagrees is False

    def test_mixed_evidence_including_the_expected_class_does_not_flag(self):
        tp = "Interspersed_Repeat;Transposable_Element;Class_II_DNA_Transposition"
        hits = [hit(query_accession="PF00078"), hit(query_accession="PF00872")]
        assert classcheck.check(tp, hits).disagrees is False

    def test_the_class_map_covers_every_order_it_should(self):
        orders = set(classcheck.domain_orders().values())
        unmapped = orders - set(classcheck._ORDER_CLASS)
        # DIRS/Crypton spans both worlds and 'domesticated' says nothing about
        # transposition, so both are deliberately unmapped.
        assert unmapped == {"DIRS/Crypton", "domesticated"}


class TestCuratedTable:
    def test_ships_with_the_package(self):
        accessions = proteins.curated_accessions()
        assert len(accessions) > 100
        assert all(a.startswith("PF") for a, _ in accessions)

    def test_names_are_present_for_every_accession(self):
        assert all(name for _, name in proteins.curated_accessions())

    def test_no_duplicate_accessions(self):
        accessions = [a for a, _ in proteins.curated_accessions()]
        assert len(accessions) == len(set(accessions))

    def test_the_pfam_blind_superfamilies_are_documented(self):
        """Each one is why RepeatPeps cannot simply be dropped."""
        assert set(proteins.PFAM_BLIND_SUPERFAMILIES) == {
            "DNA/PiggyBac", "DNA/Maverick", "DNA/Cryp", "LINE/Penelope"
        }
        assert all(reason for reason in proteins.PFAM_BLIND_SUPERFAMILIES.values())

    def test_extracts_only_the_pfam_blind_entries(self, tmp_path):
        source = tmp_path / "peps.lib"
        source.write_text(
            ">a_pol#LTR/Gypsy desc\nMKV\n"
            ">b_tnp#DNA/PiggyBac desc\nMKW\n"
            ">c_pol#LINE/Penelope desc\nMKY\n"
            ">d_tnp#DNA/hAT-Ac desc\nMKZ\n"
        )
        dest = tmp_path / "subset.fa"
        assert proteins.extract_pfam_blind(source, dest) == 2
        text = dest.read_text()
        assert "PiggyBac" in text and "Penelope" in text
        assert "Gypsy" not in text and "hAT-Ac" not in text

    def test_signature_changes_with_the_table(self, tmp_path, monkeypatch):
        """An edited domain table must rebuild rather than reuse a stale library."""
        before = proteins._signature(False, None)
        fake = tmp_path / "te_domains.tsv"
        fake.write_text("pfam_acc\tname\n PF99999\tmade up\n")
        monkeypatch.setattr(proteins, "TE_DOMAINS", fake)
        assert proteins._signature(False, None) != before

    def test_deep_and_default_get_different_caches(self):
        assert proteins._signature(True, None) != proteins._signature(False, None)


class TestPartialBuildsAreNeverReused:
    """Every reuse guard in ``proteins`` reads "exists" as "finished", and the
    two slow producers are the ones users interrupt. A truncated file surviving
    into the cache means every later run searches part of the library and says
    nothing about it — which is how a real cache ended up holding 69 of 130
    models while its stamp read ``pfam:130``.
    """

    def _serve(self, monkeypatch, fail_after: int | None = None):
        calls = {"n": 0}

        def fake_urlopen(request, timeout=None):
            calls["n"] += 1
            if fail_after is not None and calls["n"] > fail_after:
                raise KeyboardInterrupt("user hit Ctrl-C mid-fetch")

            class Response:
                @staticmethod
                def read():
                    return b"HMMER3/f model\nNAME  fake\n//\n"

            return Response()

        monkeypatch.setattr(proteins.urllib.request, "urlopen", fake_urlopen)
        monkeypatch.setattr(proteins.time, "sleep", lambda _: None)
        return calls

    def test_an_interrupted_fetch_leaves_nothing_to_reuse(self, tmp_path, monkeypatch):
        self._serve(monkeypatch, fail_after=2)
        dest = tmp_path / "pfam.hmm"
        with pytest.raises(KeyboardInterrupt):
            proteins.fetch_pfam_hmms(["PF1", "PF2", "PF3", "PF4"], dest, log=lambda *_: None)
        assert not dest.exists(), "a truncated fetch must not look like a finished one"
        assert not dest.with_name("pfam.hmm.partial").exists()
        assert not dest.with_name("pfam.hmm.count").exists()

    def test_a_finished_fetch_records_what_it_actually_got(self, tmp_path, monkeypatch):
        self._serve(monkeypatch)
        dest = tmp_path / "pfam.hmm"
        got = proteins.fetch_pfam_hmms(["PF1", "PF2"], dest, log=lambda *_: None)
        assert got == 2 and dest.exists()
        assert dest.with_name("pfam.hmm.count").read_text().strip() == "2/2"

    def test_unreachable_accessions_are_counted_not_assumed(self, tmp_path, monkeypatch):
        """The sidecar carries the searchable count, so the stamp cannot claim
        models the library does not hold."""
        def fake_urlopen(request, timeout=None):
            if "PF2" in request.full_url:
                raise OSError("upstream gone")

            class Response:
                @staticmethod
                def read():
                    return b"HMMER3/f model\nNAME  fake\n//\n"

            return Response()

        monkeypatch.setattr(proteins.urllib.request, "urlopen", fake_urlopen)
        monkeypatch.setattr(proteins.time, "sleep", lambda _: None)
        dest = tmp_path / "pfam.hmm"
        got = proteins.fetch_pfam_hmms(["PF1", "PF2", "PF3"], dest, log=lambda *_: None)
        assert got == 2
        assert dest.with_name("pfam.hmm.count").read_text().strip() == "2/3"

    def test_a_failed_build_leaves_no_output(self, tmp_path):
        dest = tmp_path / "tier.bhmm"

        def produce(out):
            out.write_bytes(b"half a model")
            raise proteins.LibraryError("bathbuild died")

        with pytest.raises(proteins.LibraryError):
            proteins._build_atomic(dest, produce)
        assert not dest.exists()
        assert list(tmp_path.iterdir()) == []

    def test_a_successful_build_lands_at_the_final_path(self, tmp_path):
        dest = tmp_path / "tier.bhmm"
        proteins._build_atomic(dest, lambda out: out.write_bytes(b"a whole model"))
        assert dest.read_bytes() == b"a whole model"
        assert not dest.with_name("tier.bhmm.partial").exists()

    def test_a_finished_stamp_does_not_vouch_for_a_truncated_fetch(self, tmp_path):
        """The completion stamp is written once at the end, so it survives a
        build whose fetch was cut short. Reuse has to check tier 1 itself."""
        (tmp_path / "pfam.hmm").write_text("HMMER3/f\nNAME  only-one\n//\n")
        assert not proteins._tier1_trustworthy(tmp_path, deep=False)
        (tmp_path / "pfam.hmm.count").write_text("130/130\n")
        assert proteins._tier1_trustworthy(tmp_path, deep=False)

    def test_a_deep_library_has_no_tier_one_to_vouch_for(self, tmp_path):
        assert proteins._tier1_trustworthy(tmp_path, deep=True)


class TestTierTwoIsNeverStale:
    """Tier 2 is the only evidence for piggyBac, Maverick, Crypton and Penelope,
    so a stale or truncated subset makes those domains quietly absent. These
    drive build() end to end, with bathconvert and bathbuild faked and tier 1
    already fetched, so neither BATH nor the network is touched."""

    PEPS = ">p1#DNA/PiggyBac\nMKVL\n>p2#LTR/Gypsy\nMKKA\n>p3#DNA/Maverick\nMAAA\n"

    @pytest.fixture
    def toolchain(self, tmp_path, monkeypatch):
        monkeypatch.setenv("TEAID_CACHE", str(tmp_path / "cache"))
        peps = tmp_path / "RepeatPeps.lib"
        peps.write_text(self.PEPS)
        calls = []

        def fake_run(command):
            calls.append(command[0])
            Path(command[1]).write_bytes(b"built from " + Path(command[2]).read_bytes())

        monkeypatch.setattr(proteins, "_require", lambda tool: tool)
        monkeypatch.setattr(proteins, "_run", fake_run)
        home = proteins.cache_root() / proteins._signature(False, peps)
        home.mkdir(parents=True)
        (home / "pfam.hmm").write_text("HMMER3/f\n//\n")
        n = len(proteins.curated_accessions())
        (home / "pfam.hmm.count").write_text(f"{n}/{n}\n")
        return peps, home, calls

    @staticmethod
    def quiet(*_):
        pass

    def test_an_interrupted_extraction_leaves_no_subset(self, toolchain, monkeypatch):
        peps, home, _ = toolchain

        def cut_short(source, dest):
            dest.write_text(">p1#DNA/PiggyBac\nMK")
            raise KeyboardInterrupt("Ctrl-C mid-extraction")

        monkeypatch.setattr(proteins, "extract_pfam_blind", cut_short)
        with pytest.raises(KeyboardInterrupt):
            proteins.build(repeatpeps=peps, log=self.quiet)
        assert not (home / "pfam_blind.fa").exists()

    def test_editing_the_superfamily_table_rebuilds_tier_two(self, toolchain, monkeypatch):
        peps, home, calls = toolchain
        proteins.build(repeatpeps=peps, log=self.quiet)
        assert "LTR/Gypsy" not in (home / "pfam_blind.fa").read_text()
        monkeypatch.setitem(proteins.PFAM_BLIND_SUPERFAMILIES, "LTR/Gypsy", "test")
        calls.clear()
        proteins.build(repeatpeps=peps, log=self.quiet)
        assert "LTR/Gypsy" in (home / "pfam_blind.fa").read_text()
        assert "bathbuild" in calls

    def test_a_rebuild_cut_short_leaves_no_stamp(self, toolchain, monkeypatch):
        """Otherwise the old stamp vouches for a library the rebuild had begun
        to replace, and the next run reuses it."""
        peps, home, _ = toolchain
        proteins.build(repeatpeps=peps, log=self.quiet)
        assert (home / "default.done").exists()

        def interrupted(*a, **k):
            raise KeyboardInterrupt("Ctrl-C mid-rebuild")

        monkeypatch.setattr(proteins, "fetch_pfam_hmms", interrupted)
        with pytest.raises(KeyboardInterrupt):
            proteins.build(repeatpeps=peps, force=True, log=self.quiet)
        assert not (home / "default.done").exists()

    def test_a_subset_from_before_the_sidecar_is_checked_not_rebuilt(self, toolchain):
        """Pins new behaviour rather than an old bug: existing caches heal for
        the cost of one extraction, without a minutes-long bathbuild."""
        peps, home, calls = toolchain
        proteins.build(repeatpeps=peps, log=self.quiet)
        (home / "pfam_blind.fa.keys").unlink()
        calls.clear()
        proteins.build(repeatpeps=peps, log=self.quiet)
        assert calls == []
        assert (home / "pfam_blind.fa.keys").exists()

    def test_concurrent_first_builds_queue_instead_of_racing(self, toolchain, monkeypatch):
        """Two builds of one cold library: the second must wait for the first and
        then reuse it, so each tool runs once. Without the lock both build, and
        they write the same files at the same time."""
        import threading
        import time

        peps, home, calls = toolchain
        slow = proteins._run

        def slow_run(command):
            time.sleep(0.3)
            slow(command)

        monkeypatch.setattr(proteins, "_run", slow_run)
        results = []
        workers = [threading.Thread(target=lambda: results.append(
            proteins.build(repeatpeps=peps, log=self.quiet))) for _ in range(2)]
        workers[0].start()
        time.sleep(0.05)
        workers[1].start()
        for worker in workers:
            worker.join(timeout=10)
        assert len(results) == 2
        assert calls.count("bathbuild") == 1 and calls.count("bathconvert") == 1
        assert (home / "default.done").exists()

    def test_a_deep_or_peps_less_cache_has_no_tier_two_to_vouch_for(self, tmp_path):
        assert proteins._tier2_current(tmp_path, deep=True, peps=None)
        assert proteins._tier2_current(tmp_path, deep=False, peps=None)


class TestRepeatPepsClassMapping:
    """Tier-2 hits have no Pfam accession, so without this the four
    superfamilies tier 2 exists to cover could never reach the class check."""

    @staticmethod
    def _hit(label):
        return hit(query=f"SOMEPROT_tnp#{label}", query_accession="-")

    def test_a_dna_transposon_hit_reads_as_class_two(self):
        tp = "Interspersed_Repeat;Transposable_Element;Class_I_Retrotransposition"
        result = classcheck.check(tp, [self._hit("DNA/PiggyBac")])
        assert result.disagrees is True
        assert "SOMEPROT_tnp" in result.detail

    def test_an_ltr_hit_reads_as_class_one(self):
        tp = "Interspersed_Repeat;Transposable_Element;Class_II_DNA_Transposition"
        assert classcheck.check(tp, [self._hit("LTR/Gypsy")]).disagrees is True

    def test_agreement_does_not_flag(self):
        tp = "Interspersed_Repeat;Transposable_Element;Class_II_DNA_Transposition;hAT"
        assert classcheck.check(tp, [self._hit("DNA/PiggyBac")]).disagrees is False

    def test_penelope_is_class_one(self):
        assert classcheck._class_of_repeatpeps("LINE/Penelope") == "I"
        assert classcheck._class_of_repeatpeps("YR/DIRS") == "I"

    def test_crypton_never_votes(self):
        """Filed under DNA but integrates with a tyrosine recombinase, so it is
        evidence for neither class."""
        assert classcheck._class_of_repeatpeps("DNA/Cryp") is None
        tp = "Interspersed_Repeat;Transposable_Element;Class_I_Retrotransposition"
        assert classcheck.check(tp, [self._hit("DNA/Cryp")]).disagrees is False

    def test_an_unknown_label_never_votes(self):
        assert classcheck._class_of_repeatpeps("Unknown") is None
        assert classcheck._class_of_repeatpeps(None) is None


class TestCrossTierCompetition:
    """Tiers must not compete. A blastp bitscore over a 1,000-residue ORF runs
    into the thousands where a profile-HMM bit score for a 200-position domain
    is of order 100, so a shared ranking hands every region to tier 3 — which is
    exactly what happened, leaving three named-element hits drawn and every
    interpretable Pfam domain gone."""

    @staticmethod
    def _pair():
        domain = hit(query="RVT_1", query_accession="PF00078", start=1000, end=1600,
                     score=127.0, evalue=1e-40, source="pfam")
        element = hit(query="Gyp2_Cis_pol", query_accession="-", start=900, end=3700,
                      score=1262.0, evalue=0.0, source="repeatpeps-blastp")
        return domain, element

    def test_a_named_element_does_not_displace_a_domain(self):
        domain, element = self._pair()
        kept = homology.best_per_region([domain, element])
        assert {h.query for h in kept} == {"RVT_1", "Gyp2_Cis_pol"}

    def test_competitors_within_one_tier_still_collapse(self):
        strong = hit(query="strong", start=0, end=600, score=200.0, source="pfam")
        weak = hit(query="weak", start=50, end=560, score=40.0, source="pfam")
        kept = homology.best_per_region([strong, weak])
        assert [h.query for h in kept] == ["strong"]

    def test_opting_out_restores_the_single_ranking(self):
        domain, element = self._pair()
        kept = homology.best_per_region([domain, element], per_source=False)
        assert [h.query for h in kept] == ["Gyp2_Cis_pol"]

    def test_results_stay_ordered_along_the_consensus(self):
        late = hit(query="late", start=5000, end=5200, source="pfam")
        early = hit(query="early", start=10, end=200, source="repeatpeps-blastp")
        assert [h.query for h in homology.best_per_region([late, early])] == ["early", "late"]

    def test_tiers_one_and_two_compete(self):
        """Tier-1 and tier-2 hits both have profile-HMM bit scores from one
        bathsearch, so best_per_region ranks them against each other, as it did
        before tier 2 had its own label."""
        domain = hit(query="RVT_1", start=0, end=600, score=40.0, source="pfam")
        element = hit(query="Polinton-9_NVi_polb#DNA/Maverick", query_accession="-",
                      start=50, end=560, score=200.0, source="repeatpeps-gaps")
        kept = homology.best_per_region([domain, element])
        assert [h.source for h in kept] == ["repeatpeps-gaps"]


class TestTierLabels:
    """The hit table's tier column. search() used to label every tier-2 hit
    'pfam', because it left each bathsearch hit with the dataclass default."""

    @staticmethod
    def _pair():
        return [hit(query="RVT_1", query_accession="PF00078.33"),
                hit(query="Polinton-9_NVi_polb#DNA/Maverick", query_accession="-")]

    def test_default_library(self):
        library = proteins.Library(hmm=None, repeatpeps=None,
                                   tiers=("pfam:130", "repeatpeps-gaps"))
        hits = homology.label_tiers(self._pair(), library)
        assert [h.source for h in hits] == ["pfam", "repeatpeps-gaps"]

    def test_deep_library(self):
        library = proteins.Library(hmm=None, repeatpeps=None, tiers=("deep:RepeatPeps",))
        hits = homology.label_tiers(self._pair(), library)
        assert [h.source for h in hits] == ["pfam", "repeatpeps-deep"]

    def test_a_prebuilt_library_does_not_claim_repeatpeps(self):
        library = proteins.Library(hmm=None, repeatpeps=None, tiers=("prebuilt mine.bhmm",))
        hits = homology.label_tiers(self._pair(), library)
        assert [h.source for h in hits] == ["pfam", "prebuilt"]

    def test_search_labels_its_hits(self, tmp_path, monkeypatch):
        rows = TBLOUT.replace("RVT_1                PF00078.33",
                              "Polinton-9_NVi_polb  -         ", 1)

        def fake_run(command, **_):
            Path(command[command.index("--tblout") + 1]).write_text(rows)
            return type("Done", (), {"returncode": 0, "stderr": ""})()

        monkeypatch.setattr(homology.tools, "find", lambda program, **_: Path(f"/bin/{program}"))
        monkeypatch.setattr(homology.subprocess, "run", fake_run)
        library = proteins.Library(hmm=tmp_path / "x.bhmm", repeatpeps=None,
                                   tiers=("pfam:130", "repeatpeps-gaps"))
        hits = homology.search("ACGT", library, "ltr-1_family-26")
        assert {(h.query, h.source) for h in hits} == {
            ("Polinton-9_NVi_polb", "repeatpeps-gaps"), ("RVT_1", "pfam")}


class TestRepeatPepsDatabaseIsBuiltOnce:
    def test_the_second_family_reuses_the_database(self, tmp_path, monkeypatch):
        import shutil
        import subprocess

        if shutil.which("makeblastdb") is None:
            pytest.skip("makeblastdb not installed")
        monkeypatch.setenv("TEAID_CACHE", str(tmp_path / "cache"))
        peps = tmp_path / "RepeatPeps.lib"
        peps.write_text(">p1#DNA/hAT\nMKVLAAGGHHKLMMNPQRST\n>p2#LTR/Gypsy\nMSTRVLLKKAAGGHHWWYY\n")
        real = subprocess.run
        calls = []

        def counting(command, *a, **k):
            calls.append(command[0])
            return real(command, *a, **k)

        monkeypatch.setattr(homology.subprocess, "run", counting)
        first = homology.repeatpeps_database(peps, scratch=tmp_path)
        second = homology.repeatpeps_database(peps, scratch=tmp_path)
        assert first == second and first is not None
        assert sum(Path(c).name == "makeblastdb" for c in calls) == 1


class TestModelCoverageFloor:
    """A hit spanning 8% of a model and one spanning 80% can share an E-value;
    only coverage separates them. The floor is off by default until the
    calibration against known genomes sets it."""

    def test_the_floor_is_off_by_default(self):
        short = hit(hmm_from=1, hmm_to=16, hmm_len=200)
        kept, dropped = homology.apply_coverage_floor([short], 0.0)
        assert kept == [short] and dropped == []

    def test_hits_below_the_floor_are_set_aside(self):
        short = hit(hmm_from=1, hmm_to=16, hmm_len=200)      # 8% of the model
        long = hit(hmm_from=1, hmm_to=160, hmm_len=200)      # 80%
        kept, dropped = homology.apply_coverage_floor([short, long], 0.5)
        assert kept == [long] and dropped == [short]

    def test_tier_three_is_exempt(self):
        """A blastp hit's 'coverage' is the fraction of its ORF, not of a model,
        so the floor does not apply to it."""
        blastp = hit(hmm_from=1, hmm_to=10, hmm_len=200, source="repeatpeps-blastp")
        kept, _ = homology.apply_coverage_floor([blastp], 0.5)
        assert kept == [blastp]


class TestConfidenceGate:
    """The default sheet holds back weak tier-2 hits and lets a Pfam domain
    keep its region. On the fly and human families of the 2026-10-13 benchmark
    run that cut the drawn hits naming the wrong order from 105 to 21.
    --weak-hits and --deep turn both rules off."""

    @staticmethod
    def _tier2(**overrides):
        base = dict(query="Polinton-5_NVi_int#DNA/Maverick", query_accession="-",
                    start=2000, end=2600, score=30.0, evalue=3.8e-4, source="repeatpeps-gaps")
        base.update(overrides)
        return hit(**base)

    def test_a_weak_tier_two_hit_is_left_out_and_says_why(self):
        weak = self._tier2()
        chosen = homology.select_for_sheet([weak])
        assert chosen.drawn == [] and chosen.weak == [weak]
        assert weak.left_out == "tier-2 hit weaker than E 1e-05"

    def test_a_tier_two_hit_at_the_cutoff_is_drawn(self):
        sure = self._tier2(evalue=1e-5)
        assert homology.select_for_sheet([sure]).drawn == [sure] and sure.left_out == ""

    def test_a_weak_pfam_hit_is_not_held_back(self):
        """The cutoff is for tier 2 only. A Pfam hit is drawn down to
        --homology-evalue."""
        domain = hit(evalue=1e-4, source="pfam")
        assert homology.select_for_sheet([domain]).drawn == [domain]

    def test_a_pfam_domain_keeps_its_region_against_a_stronger_tier_two_model(self):
        domain = hit(query="rve", start=0, end=600, score=40.0, source="pfam")
        model = self._tier2(start=50, end=560, score=200.0, evalue=1e-50)
        chosen = homology.select_for_sheet([domain, model])
        assert chosen.drawn == [domain] and chosen.collapsed == [model]
        assert model.left_out == "overlaps rve; a Pfam domain keeps the region"

    def test_a_tier_two_model_keeps_a_region_no_pfam_domain_claims(self):
        domain = hit(query="rve", start=0, end=600, score=40.0, source="pfam")
        model = self._tier2(start=900, end=1500, score=200.0, evalue=1e-50)
        assert homology.select_for_sheet([domain, model]).drawn == [domain, model]

    def test_turning_the_gate_off_draws_weak_hits_and_ranks_by_score(self):
        domain = hit(query="rve", start=0, end=600, score=40.0, source="pfam")
        model = self._tier2(start=50, end=560, score=200.0, evalue=1e-50)
        weak = self._tier2(start=2000, end=2600)
        chosen = homology.select_for_sheet([domain, model, weak], gate=False)
        assert chosen.drawn == [model, weak] and chosen.weak == []
        assert domain.left_out == "overlaps Polinton-5_NVi_int, which scores higher"

    def test_tier_three_is_never_held_back(self):
        named = hit(query="Gyp2_Cis_pol", query_accession="-", start=0, end=3000,
                    score=900.0, evalue=1e-4, source="repeatpeps-blastp")
        assert homology.select_for_sheet([named]).drawn == [named]

    def test_the_coverage_floor_still_applies_and_says_why(self):
        short = hit(hmm_from=1, hmm_to=16, hmm_len=200)
        chosen = homology.select_for_sheet([short], floor=0.5)
        assert chosen.short == [short] and short.left_out == "spans under 50% of its model"

    def test_a_second_selection_forgets_the_first_ones_reasons(self):
        weak = self._tier2()
        homology.select_for_sheet([weak])
        homology.select_for_sheet([weak], gate=False)
        assert weak.left_out == ""
