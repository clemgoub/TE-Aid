# TE-Aid v2 [![publication](https://img.shields.io/badge/v1_publication:-Mobile_DNA-blue)](https://doi.org/10.1186/s13100-021-00259-7)

<img src=https://i.imgur.com/pxxR3Ec.png width="500">

> **🚧 This is the `v2` development branch** — a Python rewrite, still incomplete.
> For the published, stable version (`shell`+`R`, [Mobile DNA 2022](https://doi.org/10.1186/s13100-021-00259-7)),
> use the [`v1-legacy`](https://github.com/clemgoub/TE-Aid/tree/v1-legacy) branch,
> which also carries the full v1 documentation.

**TE-Aid** builds a single **evidence sheet for one TE family** to support manual
curation. It renders evidence and leaves the verdict to the curator — it never
asserts a classification.

The working brief for this rewrite, including every settled design decision, is
[`docs/BRIEF_v2.md`](docs/BRIEF_v2.md).

## What changes in v2

1. **Annotation-driven, not search-driven.** v1 rediscovered copies with
   `blastn`, which misses diverged copies and splits elements at indels. v2
   reads an annotation you already trust — RepeatMasker `.out`, GFF3, or BED16 —
   so coordinates, divergence and strand are read, not re-derived. No
   `makeblastdb`, no genome-wide search: seconds per family.
2. **Python, with an interactive HTML sheet** (static PDF/PNG retained for papers).
3. **Stockholm (Dfam seed) input** — a seed carries the copies, their loci, the
   alignment and the consensus in one file.
4. **Stronger homology evidence**: frameshift-aware translated pHMM search (BATH),
   and nucleotide hits against the known TE families Dfam has curated (RMBlast).

## Status

| Step | State |
|---|---|
| Package skeleton, CLI, annotation readers (`.out` / GFF3 / BED16) | ✅ done |
| Panels 1–3 (copies vs divergence · coverage · self dot-plot) | ✅ done |
| Interactive HTML sheet + static export, light and dark | ✅ done |
| Panel 4 (structure: terminal-repeat candidates) | ✅ done |
| `--stk` Stockholm seed input, `--pipeline`, `--seed-qc` | ✅ done |
| Panel 5 (ORFs + protein homology, BATH) | ✅ done |
| `#=GF TP` disagreement flag | ✅ done |
| Benchmark (cost and relative sensitivity) | ✅ run once and closed, see [`bench/README.md`](bench/README.md) |
| Known-TE rows in panel 5 (`rmblastn` vs Dfam's curated families) | ✅ done |
| One class nomenclature (Dfam label + Wicker code) | ✅ done |
| TSD detection, `#=GF TD` output | ⬜ |
| `--genome` route (v1's blastn search) and v1's input flags | ✅ done |
| Panel 7 (consensus vs library entries) | ⬜ needs an agreed input hook |
| Batch mode: `--all`, `--families`, `-j`, `results.tsv`, `index.html` | ✅ done |
| CLI pass · GUI | ⬜ raised, not yet scoped |

The remaining steps are numbered and tracked in
[`docs/BRIEF_v2.md`](docs/BRIEF_v2.md) §6, which is the authority on order and
on what "done" means for each; this table is a summary of it.

The sheet keeps **v1's 2×2 quadrant layout** — copies vs divergence and coverage
on top, the self dot-plot (square, 1:1) and structure below — so the whole family
is readable at a glance. The bottom-right quadrant splits: panel 4 shows what the
dot-plot implies (terminal repeats), panel 5 shows what sequence annotation
implies (ORFs with their protein domains inlaid).

Copies are counted as insertions, not annotation rows: rows that share an ID
(RepeatMasker `ID`, BED16 column 16) are one copy, and panel 1 marks where each
was split, with a dashed grey stretch for consensus the copy lacks and a tick for
sequence the genome carries that the consensus does not. Hover either for its
length. The lines thicken as you zoom in on panel 1, and zoomed in to a quarter
of the consensus or closer each tick carries its insertion's size.
`--no-group-fragments` counts rows. Each panel's legend sits under that panel.

ORFs keep v1's strand convention — black outline forward, red reverse — and
protein domains keep **v1's TE-class colours**: green LTR, blue LINE, salmon DNA
transposon.

## Install

```bash
git clone -b v2 https://github.com/clemgoub/TE-Aid.git
cd TE-Aid
python3 -m venv .venv && source .venv/bin/activate
pip install -e .              # add '[static]' for PNG/PDF export via kaleido
```

Or with conda, from the same clone:

```bash
conda env create -f environment.yml
conda activate teaid-v2
```

Conda installs RMBlast and BATH from bioconda into that environment (BATH
2.0.0rc7 there), and TE-Aid then downloads no programs. A bioconda package named `te-aid-v2` is planned
for the v2.0.0 release ([draft recipe](packaging/bioconda/te-aid-v2/meta.yaml)).
The bioconda package `te-aid` stays at v1, for the pipelines that depend on it.

Requires Python ≥ 3.10. TE-Aid finds ORFs itself, with the rules of EMBOSS
`getorf`, so EMBOSS is not needed.

TE-Aid installs five more things for itself, on first use or ahead of time with
`teaid --setup`:

| What | From | Download | Kept on disk |
|---|---|---|---|
| RMBlast 2.17.1 (`rmblastn`, and the BLAST+ programs `blastn`, `blastp`, `makeblastdb`, `blastdbcmd`) | <https://www.repeatmasker.org/rmblast/> | 186 MB (macOS arm64) or 237 MB (Linux x64) | 137 MB |
| BATH 2.0.0-rc9 (`bathsearch`, `bathbuild`, `bathconvert`) | <https://github.com/TravisWheelerLab/BATH/releases/tag/v2.0.0-rc9> | 4 to 6 MB | 4 MB |
| Dfam's curated families, 30,646 in Dfam 4.0 | <https://www.dfam.org/releases/current/families/> | 31 MB | 81 MB |
| RepeatPeps.lib of Dfam 4.0, 18,011 proteins | the root file of Dfam's FamDB, <https://www.dfam.org/releases/current/families/FamDB/> | 61 MB, unpacked to 448 MB while TE-Aid reads it | 18 MB |
| The protein library (below) | InterPro, and RepeatPeps.lib | 130 small requests | 240 MB |

They go under `~/.teaid/`, or `$TEAID_CACHE` when that is set. TE-Aid checks the
RMBlast and BATH packages against SHA-256 checksums recorded in
[`teaid/tools.py`](teaid/tools.py), test-runs each program it keeps, and checks
Dfam's files against the md5 checksums Dfam publishes beside them.

TE-Aid looks for each program in its own install first, then beside the Python
that runs it (a conda environment's `bin/`), then downloads it, then looks on
`PATH`. `teaid --check` prints where each program comes from and downloads
nothing.

- **A machine without network access:** run `teaid --setup` once where there is
  access to the same `~/.teaid/` (a login node, say). With `TEAID_OFFLINE=1`
  TE-Aid downloads nothing and uses what is there.
- **Another platform:** the RMBlast authors build packages for Linux x64 and
  macOS arm64 only. Elsewhere TE-Aid uses the BLAST+ programs and `rmblastn`
  found on `PATH`. Without `rmblastn` it leaves the known-TE rows out and says
  so.
- **BATH on Linux:** the BATH 2.0.0-rc9 Linux builds need glibc 2.43 or later
  on x64 and 2.38 or later on arm64. Rocky Linux 9 and RHEL 9 have 2.34. Where
  a build does not run, TE-Aid uses a `bathsearch` on `PATH`, which you can
  build from the BATH source or install from bioconda.
- **A failed install:** when a download fails, or a downloaded program does not
  run on the machine, TE-Aid warns, falls back to `PATH`, and does not download
  again until you run `teaid --setup`.
- **Usage statistics:** RMBlast reports usage statistics to repeatmasker.org,
  as BLAST+ does to NCBI: the program version, some options, and the sizes of
  the database and the query, without sequences. TE-Aid does not change that
  setting. `export BLAST_USAGE_REPORT=false` turns it off.

> **The v1 files are still in this branch and are not used by v2.** `TE-Aid`,
> `consensus2genome.R`, `blastndotplot.R`, `Run-c2g.R`, `reduce.cpp`,
> `loop_TE-Aid.sh`, `extractfasta.sh`, `getlength.sh`, `dev/` and `Example/` are
> the published shell+R implementation, kept here until the `v2.0` tag. In
> particular **do not use `TE_AID.yml`** — it is v1's conda environment, pinning
> R and EMBOSS with no Python and no BATH. Use the venv or `environment.yml` above.

### The protein library

Panel 5 searches a library in three tiers:

| Tier | What | Size |
|---|---|---|
| 1 | 130 curated Pfam TE domains ([`teaid/data/te_domains.tsv`](teaid/data/te_domains.tsv)) | 7.3 MB |
| 2 | pHMMs for the superfamilies Pfam cannot model — piggyBac, Maverick, Crypton, Penelope | 225 MB |
| 3 | `blastp` of ORF peptides against all of RepeatPeps, as v1 did | 17 MB |

**The first run builds it, and that takes a while:** roughly 130 sequential
requests to InterPro plus two `bathbuild` passes — about **5 minutes and ~240 MB**,
network permitting. Every later run reuses the cache and costs ~10 s per family.
The build is safe to interrupt: it writes through temporary files and renames, so
a cancelled build leaves nothing behind and simply restarts.

The cache lives under `$TEAID_CACHE`, or `~/.teaid/proteins/` if that is unset,
and is keyed by a hash of the domain table, so editing the table rebuilds rather
than silently reusing a stale library. Three flags cover the awkward cases:

- `--proteins FILE` — search a **prebuilt** library and skip the build entirely.
  The route for offline or read-only machines. It replaces tiers 1–2 only;
  tier 3 still runs when RepeatPeps.lib is found.
- `--rebuild-proteins` — force a rebuild, if a cache is ever suspect.
- `--repeatpeps FILE` — use another `RepeatPeps.lib` than the one TE-Aid fetches.

Tiers 2 and 3 need **`RepeatPeps.lib`**. RepeatMasker 4.2.4 no longer ships it:
RepeatMasker reads it from the root file of Dfam's FamDB, and TE-Aid does the
same (see the table above). When TE-Aid has no copy and cannot fetch one, it
looks for an older [RepeatMasker](https://www.repeatmasker.org/) installation in
`~/`, `~/Downloads/RepeatMasker/Libraries/`, `/usr/local/RepeatMasker/Libraries/`,
`/opt/RepeatMasker/Libraries/` and `/opt/homebrew/share/RepeatMasker/Libraries/`.
**Without it you still get a useful protein row** from tier 1 alone — you lose
only the four superfamilies Pfam cannot model, and the sheet says so.

`--deep` searches the whole of RepeatPeps as pHMMs, which is **~6.4 GB**. It
*replaces* tiers 1–2 rather than adding to them, so a deep run has no Pfam
accessions and panel 5 loses its order-derived colours. Tier 3 runs as in any
other mode. See [`docs/BRIEF_v2.md`](docs/BRIEF_v2.md) §5.1a for why it is not
the default.

### What panel 5 draws by default

By default panel 5 draws these hits and lists the rest in the table under the
grid:

- A tier-1 hit is drawn at E ≤ 1e-3 (`--homology-evalue`).
- A tier-2 hit is drawn at E ≤ 1e-5.
- Where a Pfam domain and a tier-2 model overlap by half of the shorter one,
  the Pfam domain keeps the region, even when the tier-2 model scores higher.
- A tier-3 hit is always drawn: an ORF of at least `--min-orf` nt that matches
  a RepeatPeps protein at E ≤ 1e-5.

Tier 2 is one pHMM per RepeatPeps protein. On the curated fly and human
families of the 2026-10-13 benchmark run, the two tier-2 rules lowered the
share of drawn hits contradicting the family's order from 8.8% to 1.6% and from
3.9% to 0.9%. We chose both rules after that run, on the same hits, and no
second run has tested them. [`bench/README.md`](bench/README.md) gives the
counts. They include a set of Maverick families where the share rises from 1.8%
to 14.3%.

To see what the default holds back, use one of two flags, **at your own risk**:

- `--weak-hits` turns both tier-2 rules off and searches the same library.
- `--deep` searches all of RepeatPeps as pHMMs and holds nothing back.

A sheet made with either flag says so in its notes.

### Known TEs

Under the ORFs, panel 5 draws the **known TE families the consensus aligns to**,
as pale bars with the family's name above. A SINE, a MITE or a solo LTR encodes
no protein, so these rows are the only homology evidence on its sheet.

The search is `rmblastn` against Dfam's curated families, with the settings
RepeatClassifier uses for the same search: minimum score 250, gap penalties
−25 and −5, word size 7, RepeatModeler's `comparison.matrix`, and scores
adjusted for low-complexity sequence. TE-Aid draws the hits and goes no
further. RepeatClassifier then adds the scores up per class and names one
class; here that is left to the curator. RepeatClassifier also masks simple
repeats in the query with TRF and RepeatMasker before it searches, and TE-Aid
does not.

- The panel draws one hit per region, the strongest, and at most six. The
  table under the grid lists the 200 strongest with the reason each other one
  was not drawn, and counts how many families were hit in each class. `-t`
  writes every hit to `<stem>.known_te_hits.tsv`.
- A consensus that is itself in Dfam hits its own entry at 0% substitutions.
- `--known-tes FILE` searches your own FASTA library instead. Its headers must
  be RepeatMasker's, `name#Class/Family`.
- `--rebuild-known-tes` fetches the current Dfam release again. Until you ask,
  TE-Aid keeps the release it has, so results do not change between runs.
- `--no-known-tes` skips the search. On the eight consensi tried so far it
  took 0.3 to 17 s each on one thread; the slowest was 11.6 kb long.

A hit labelled **`2fs`** or **`1⊗`** carries that many frameshifts or in-frame
stops: a domain that was once coding and has since been disrupted. Finding one is
a different result from finding nothing, and an ORF-finder-then-align search
cannot find it at all — which is the whole reason the search is BATH. A hollow
arrow labelled **`=`** is a tier-3 `blastp` match to a *named element* rather
than a domain model.

Panel 5 draws only as many hits as it can show legibly, choosing the strongest
within each tier. **Every hit found is listed in an expandable table under the
grid**, and can be exported with *Download TSV* or *Copy TSV*. A hit that is not
drawn is dimmed there, and the last column gives the reason: held back as a weak
tier-2 hit, short of `--min-model-coverage`, overlapped by a stronger hit, or
beyond the rows the panel has room for.

## Usage

```bash
teaid --annot genome.fa.out \
      --consensus families.fa \
      --family rnd-1_family-257 \
      --output sheets/
```

This writes `sheets/rnd-1_family-257.teaid.html`. Add `--static png` (or `pdf`,
`svg`) for a publication figure alongside it, and `--theme dark` for a dark sheet.

The sheet states its own provenance under the title — which inputs built it, and
the **detected** annotation format, so a misdetection is visible rather than
silent:

```
from  seed families.stk (Stockholm, 44 sequences)  +  annotation genome.fa.out (rmout)
```

Each quadrant sits on its own card. The toolbar stays at the top of the page as
you scroll. In the HTML sheet you can drag to pan, scroll to zoom, and
double-click a panel to autoscale it. **Reset view** returns all four quadrants to the full consensus
span at once — unlike Plotly's built-in reset, which autoscales each panel
independently and so leaves them on different x-ranges. Each panel title carries
a faded **?**: hover it for what the panel shows and the trap it exists to avoid.
The markers are dropped from static exports, where a question mark would have no
answer.

The HTML sheet loads plotly.js from a CDN, so **viewing** it needs network access
— it is written fine offline but renders blank without one. Static exports
(`--static png|pdf|svg`) are self-contained and are the right choice for
archiving or for an air-gapped machine.

The annotation format is detected from the file's content, not its extension —
`.bed` files converted from `.out` are common enough that extensions cannot be
trusted. Override with `--annot-format` if detection gets it wrong.

### Input routes

Four, and they compose:

| Route | Flags |
|---|---|
| annotation you trust | `--annot FILE --consensus FASTA --family NAME` |
| genome search (v1's route) | `-q consensus.fa -g genome.fa` (or `--genome`, `--blastn`) |
| Stockholm seed | `--stk FILE [--family ID]` |
| **both together** | `--stk FILE` with `--annot FILE` or `--genome FASTA` |

The last is not a contest between the two. The seed says which copies were
*chosen*; the annotation says which *exist*. Given both, the seed supplies the
consensus and the seed-QC panels while panels 1–2 show every annotated genomic
copy, and the sheet states the comparison — `panels 1-2 show 515 annotated
genomic copies; the seed uses 44`. That ratio is the QC signal.

**v1 command lines run as they are.** Every v1 flag is accepted, and all but
two keep their v1 meaning, including `-f` (full-length threshold) and `-t`/`-T`
(tables). `-D` is ignored, since panel 3 replaces the dotmatcher plot. With `-r`,
TE-Aid keeps the best-scoring hit per stretch of genome and joins the pieces of
an interrupted copy, which v1's rule did not. The one new short flag is `-n` for
the family name.

### From a Stockholm seed

A Dfam seed alignment carries the copies, their genomic loci, the alignment and
the consensus in one file, so nothing else is needed:

```bash
teaid --stk families.stk --family rnd-1_family-257 --seed-qc -o sheets/
```

`--seed-qc` appends the seed-QC panels below the grid. Panel 6 follows the shape
of [Dfam's own seed-alignment track](https://dfam.org/family/DF000001423/browser):
a coverage band split into sequences that match the consensus and sequences that
differ, over a pileup of the individual seed sequences drawn as their aligned
runs, so an internal deletion shows as a gap in a lane rather than being smoothed
over. Dfam's 3-sequence floor is a rule across the band and stretches falling
short are shaded. Panel 8 shows the seed's `#=GF TP` as a supplied claim to be
checked, not as a conclusion.

Splitting coverage by agreement matters: a column with 43 aligned sequences of
which 25 disagree is not 43 sequences of support, and depth alone hides that.

`--seed-qc` is off by default, so the default sheet is the same four quadrants
whatever the input was.

Sequence identifiers are Smitten format, in either the 4-part
(`GCA_951799975.1:OX637595.1:15848-16090_+`) or the 2-part
(`OY720097.1:14692470-14693460_+`) shape; both are read, and their 1-based
closed coordinates are converted to the package's 0-based half-open convention
on the way in.

`--pipeline` reverses the input priority to seed-first, for callers whose primary
artefact is a seed.

Run `teaid --help` for the full option list.

### A whole library at once

```bash
teaid --annot genome.fa.out --consensus families.fa --all -j 8 -o sheets/
```

`--all` draws every family with annotated copies, or every seed record with
`--stk`. `--families FILE` draws a list instead, one name per line; the output
of `tools/select_families.py` works as it is. Each input is read once, and
`-j` draws that many families at a time. Beside the sheets go `results.tsv`,
one row per family with its exit code and warnings, and `index.html`, a contact
sheet grouped by TE class. The run exits 8 if any family failed.

### A note on divergence

TE-Aid reads `perc_div` as divergence from the consensus in every input it
takes: a RepeatMasker `.out`, BED16, GFF3 or a Dfam seed. On the genome route
the axis says it is a blastn identity instead. Some files report no divergence
at all, and TE-Aid **never plots an absent divergence as zero**, since a zero
there would read as a pristine, very recent insertion. Copies with no divergence
are left out of panel 1 and counted in the axis label. For a BED16 file whose
producer reports something else, such as a tandem caller's array homogeneity,
`--divergence-kind` says so for the whole file.

### Class names

TE-Aid prints a TE class under one name whatever name the input used: the
Dfam/RepeatMasker label, then the three-letter code of Wicker et al. (2007)
when Dfam gives one.

```
LINE/L1 · RIL      LTR/Gypsy · RLG      DNA/hAT-Charlie · DTA      DNA/Maverick · DMM
```

It reads the class from the consensus header (`name#Class/Family`), from each
RepeatPeps protein, from the Pfam table's orders and from a seed's `#=GF TP`
line. It understands these spellings:

| Given | Printed as |
|---|---|
| a Dfam/RepeatMasker label, in any case, with or without a `?` | the label and its code |
| a label of Dfam 4.0 that has since changed: `LINE/Dualen`, `LTR/DIRS`, `RC/Helitron` | `LINE/RandI · RIX`, `YR/DIRS · RYD`, `DNA/RC-Helitron1 · DHH` |
| another name for a class: `Polinton`, `Copia`, `Non-LTR Retrotransposon` | `DNA/Maverick · DMM`, `LTR/Copia · RLC`, `LINE · RIX` |
| the label RepeatPeps still uses for Penelope: `LINE/Penelope` | `PLE · RPP` |
| a Wicker code, alone or as EDTA writes it: `RLC`, `DNA/DTA` | `LTR/Copia · RLC`, `DNA/hAT · DTA` |
| a Dfam lineage | its label, or the label of the nearest node above it that has one |

When the label replaces the name in your file, the title keeps both:
`PLE · RPP (given as LINE/Penelope)`. A name the tables do not know is printed
as given. For each protein hit, the hit table has the label and the code, and
the exported TSV adds the Dfam lineage.

- TE-Aid prints the labels of Dfam classification 2.0.0. The Dfam 4.0 families
  and RepeatPeps still carry the labels of the release before. 30 of those
  labels have changed, and TE-Aid reads them and prints the 2.0.0 label.
- A Wicker code is coarser than a Dfam label: `RST` covers 30 SINE labels and
  `DTT` covers 17.
- An `X` stands for a level Dfam leaves open, as in `LINE/RandI · RIX`.
  Wicker et al. write that at an uncertain level "an X must be used".
- 25 labels have no code, among them the satellites, the RNAs and `Unknown`.

[`tools/build_classification.py`](tools/build_classification.py) builds
[`classification.tsv`](teaid/data/classification.tsv) and
[`class_aliases.tsv`](teaid/data/class_aliases.tsv) from the
[Dfam classification](https://github.com/Dfam-consortium/dfam-classification)
repository. Run it again for a new release of the classification.

### Exit codes

Non-zero codes are distinct so a pipeline can tell why a family failed, and the
ones TE-Aid diagnoses itself also print a stable slug on stderr:

```
teaid: error [no-family]: family 'x' not in families.fa
```

| Code | stderr slug | Meaning |
|---|---|---|
| 0 | — | a sheet was written (possibly with panels dropped — see below) |
| 1 | *none* | uncaught internal error; a traceback |
| 2 | `usage` | argument error |
| 3 | `no-input` | an input file is missing or unreadable, or the `--genome` route cannot run BLAST+ |
| 4 | `no-family` | the family is not in the consensus library |
| 5 | `no-evidence` | the family has nothing plottable |
| 6 | `bad-seed` | the Stockholm file could not be parsed |
| 8 | `batch-incomplete` | batch mode: at least one family failed; see `results.tsv` |

Parse the slug, not the prose. Only code 1, an uncaught exception, carries no
slug. **Exit 0 does not mean a complete sheet:** a missing
program that TE-Aid can neither find nor install drops the affected panel with a
`teaid: warning: …` line and still exits 0. Callers that need a full sheet must
check stderr for warnings.

[`docs/INTEGRATION.md`](docs/INTEGRATION.md) §3 is the full contract.

## Building on TE-Aid

TE-Aid is deliberately general — nothing in it is specific to any pipeline,
consortium or assembly. If you are writing a tool that calls it, or forking it to
add project-specific behaviour, read **[docs/INTEGRATION.md](docs/INTEGRATION.md)**:
input routes, the fail-soft contract, the coordinate and divergence conventions
that bite, using the package as a library, and how to fork so your fork can still
track upstream.

## Development

```bash
pip install -e '.[dev]'
pytest                        # ~250 tests, about 30 seconds
```

The suite never touches your real protein cache: `tests/conftest.py` redirects
`TEAID_CACHE` to a temporary directory unless you set it yourself. To exercise
the real library instead, point it at a prebuilt one:

```bash
TEAID_CACHE=dev-data/protein-cache pytest
```

A quick check that a tree is healthy rather than subtly broken — `teaid --version`
should print `teaid 2.0.0.dev0`, and:

```bash
teaid --annot dev-data/GCA_963082875.1.fa.out \
      --consensus dev-data/GCA_963082875.1-families.fa \
      --family ltr-1_family-65 -o /tmp/check
```

should end with exactly:

```
ltr-1_family-65: 13 copies (16 annotation rows), 1 full length, consensus 2,092 bp, terminal-repeat candidates: 1 LTR-like, 1 TIR-like
```

If BATH cannot be found or installed you also get `warning: protein row skipped: …`
and still exit 0 — that is the fail-soft contract working, not a broken tree.

Test data used during development comes from the
[GenomeArk systematic repeat annotations](https://genomeark.s3.amazonaws.com/index.html?prefix=downstream_analyses/repeats/systematic_annotations/RepeatModeler-v2.0.8/)
(RepeatMasker `.out`, family FASTA, and Stockholm seeds for 482 assemblies).
Downloads belong in `dev-data/`, which is git-ignored.

## Citing

The v1 method is described in
["A beginner's guide to manual curation of transposable elements"](https://doi.org/10.1186/s13100-021-00259-7),
Goubert, Craig, Bilat, Peona, Vogan & Protasio, *Mobile DNA* (2022).

Support: open an issue, or [email the maintainer](mailto:goubert.clement@gmail.com).
