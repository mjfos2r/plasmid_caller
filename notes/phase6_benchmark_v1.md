# Phase 6 benchmark, round 1

**Date:** 2026-11-13
**Context:** First formal run of the development plan's Phase 6 (validation,
benchmarking, stabilization), using the harness added at
`src/plasmid_caller/benchmark/`.

## Method

One strain per genospecies (the best-WP-represented strain in each of the
22 genospecies currently in the reference pool — `select_benchmark_strains()`),
315 replicons total. Every benchmark strain's own accessions were removed
from **both** the WP and PF32 reference pools before building a held-out
BLAST database, so no benchmark case (and no other benchmark case) could be
"helped" by its own reference still being present. Each strain's own
replicons were then classified against that held-out pool through the real
CLI pipeline, adapted into evidence (`evidence.adapt_contig`), and resolved
both ways: the legacy `decide_call()` and the new `resolve_classification()`
(Phase 5).

Run it yourself with `uv run python -m plasmid_caller.benchmark.runner`.

## Results

| Metric | Value |
|---|---|
| Legacy exact-string-match rate | 89.5% |
| Major-family accuracy (new resolver) | 96.7% |
| Subfamily accuracy (new resolver) | 91.2% |
| Coverage (not unclassified) | 75.2% |
| Unclassified rate | 0.0% |
| Ambiguous rate | 24.8% |
| Confident-but-wrong rate | 1.8% |
| Structural-variant flags | 18 fusion |

Per-genospecies major-family accuracy ranged from 83.3% (californiensis) to
100% (16 of 22 genospecies) — no genospecies failed catastrophically.

## What the ambiguous rate actually is

Spot-checked 8 of the ambiguous cases directly: every one was a genuine
PF32/WP disagreement on cp32 or lp28 subtype, e.g. PF32 called `cp32-11`
while WP called `cp32-11+12`, or PF32 called `cp9` while WP called
`lp21-cp9`. In every spot-checked case, **PF32's call matched ground
truth** — the resolver's established PF32-priority rule was already
reaching the right answer, and the "ambiguous" flag is doing exactly its
intended job: surfacing a real, honest disagreement between two correlated
methods rather than hiding it behind a silent priority rule (the old
`decide_call()` behavior). This is strong, direct evidence the Phase 5
resolver's one deliberate behavioral change from legacy is working as
designed on real, held-out data.

## A real metric bug, caught and fixed before trusting this report

The first pass computed `confident_wrong_rate` as 7.2%. Investigating the
"confident wrong" cases directly showed most of them had a **compound,
unparseable ground-truth label** (e.g. the true answer was itself
`cp32-1+5` or `cp32-7+9+12+13` — the same kind of unresolved PF32/WP
disagreement Phase 3 flagged in the reference pool itself). Judging a
confident single-family call "wrong" against a label that was never a
single answer to begin with isn't a fair test. Fixed `summarize()` to only
score confident-wrong among rows with a *resolvable* (parseable) ground
truth; the rate dropped to the real 1.8% above. (`runner.py`'s own code
comment documents this.)

## A real infrastructure bug, caught and fixed first

The very first run of this benchmark showed implausible numbers (9.4%
major-family accuracy, 85% ambiguous rate) that didn't match Phase 3's own
held-out testing. Root cause: `build_held_out_database()` built the held-out
BLAST databases without `-parse_seqids` (the flag `new_db/rebuild_database.sh`
always uses for the real database). Without it, a PF32 hit's reported id is
a generic `gnl|BL_ORD_ID|N` ordinal with no accession recoverable from it,
so every PF32 call resolved to the taxonomy fallback `"unknown"` — which
then disagreed with WP's real call on nearly everything, flooding the
ambiguous rate. Fixed by always passing `-parse_seqids` when building a
benchmark database, matching the real build script.

## Not covered by this round (deliberately scoped out)

- **Topology/completeness agreement with validated truth** and
  **structural-variant detection precision/recall**: both need
  independently-validated ground truth ("this specific assembly really is
  complete", "this really is a known fusion") this project doesn't have yet.
  Structural-variant flags are reported as raw counts here, not scored.
- **Reproducing the historical ~0.962 macro-F1** baseline: not attempted
  this round — the reference pool has changed substantially since that
  number was reported (Phase 3 curation), so it wouldn't be a fair
  comparison without first establishing what dataset that score used.
- Only 1 strain per genospecies was tested (22 total), not the full
  diversity within each genospecies. A deeper benchmark round could sample
  multiple strains per genospecies, particularly for the ones that scored
  lowest here (californiensis, tanukii, japonica, bavariensis, garinii,
  afzelii) to see if the gap is strain-specific or systematic.
