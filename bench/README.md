# Protein benchmark: status

The maintainer closed this benchmark on 2026-11-24, after one registered run and
no confirmation run.

## The registered run

The protocol is [`PROTOCOL.md`](PROTOCOL.md), signed in commit `ce51516`. We ran
it once, on 2026-10-13, at TE-Aid `61e87e3`. The hits, timings and verdict are
in [`results/2026-10-13/`](results/2026-10-13/).

| Criterion | Registered threshold | Observed | Verdict |
|---|---|---|---|
| Question 1: coverage floor | contradiction rate ≤ 2.5% on both species, ≥ 94% of agreeing hits kept | no floor meets both at E ≤ 1e-3 or 1e-5; 0.6 does at E ≤ 1e-10 | none chosen |
| A1: recall of `--deep` regions | Wilson lower bound ≥ 0.85 | 643 of 1,634, lower bound 0.37 | fail |
| A2: span of found regions | median ≥ 0.80, 60% at ≥ 0.90 | median 0.44, 5% at ≥ 0.90 | fail |
| A3: Pfam-blind superfamilies | no `--deep` region missed | 15 of 78 missed | fail |
| A4: cost of `--deep` | at least 2× the default | 29.7× | pass |

Two of the protocol's checks also failed. Nobody has followed either up.

- `--deep` reported one hit on a shuffled sequence (`R1B_NVi_gag`, E 6.9e-5).
- The CLI and the `default` arm differed by one hit on `Polinton-1_DR`
  (`Polinton-1_DEl_px`, E 6.9e-4). We did not find the cause.

## What changed afterwards

The maintainer decided on 2026-11-24 not to iterate on the benchmark, because
TE-Aid is for species whose TEs nobody has classified yet and a threshold tuned
on fly and human may not hold for them.

We then changed the default in two ways. Both were chosen **after** the run, on
its own hits, so neither is a registered result.

1. A tier-2 hit is drawn only at E ≤ 1e-5.
2. Where a Pfam domain and a tier-2 model overlap by half of the shorter one,
   the Pfam domain keeps the region.

The table shows what `homology.select_for_sheet` draws from the `default` arm's
recorded hits at E ≤ 1e-3, with the two rules off and on.

| Set | Rules | Agreeing hits drawn | Contradicting hits drawn | Contradiction rate | `--deep` regions found |
|---|---|---|---|---|---|
| fly | off | 778 | 75 | 8.8% | 252 of 504 |
| fly | on | 859 | 14 | 1.6% | 247 of 504 |
| human | off | 744 | 30 | 3.9% | 391 of 1,130 |
| human | on | 746 | 7 | 0.9% | 373 of 1,130 |
| Maverick | off | 56 | 1 | 1.8% | 56 of 69 |
| Maverick | on | 54 | 9 | 14.3% | 54 of 69 |

On the Maverick set the contradiction rate rises from 1.8% to 14.3% with the
rules on. Eight of the nine contradicting hits are Pfam's integrase domains
`rve` and `rve_3`. `teaid/data/te_domains.tsv` labels both as LTR, and with the
rules on they keep regions that a Polinton model held before. Reviewing those
two labels is still open.

With the rules on, the default search finds 61 of the 78 Pfam-blind regions
that A3 counts, against 63 with them off.

We also switched tier 3 on under `--deep`. Tier-3 hits at E ≤ 1e-5 and the
tier 1–2 hits drawn under the two rules together match 403 of the 504 fly
regions and 594 of the 1,130 human ones. RepeatPeps holds proteins from some of
these same families: matching by name, 129 of the 461 fly tier-3 hits and 253
of the 660 human ones are to a protein of the family searched. A new species
has no such entries.

## What was not done

- Nobody has tested the two rules in a second registered run. The maintainer
  deferred that until after v2.0.
- A1 to A3 still fail as registered. The default search does not recover
  everything `--deep` finds, and TE-Aid's documentation does not say that it
  does.

## Running it again

`tools/benchmark.py` still computes the registered analysis, and its docstring
gives the commands. A new run needs a newly signed protocol, because the tool
refuses to write under `bench/results/` without one.
