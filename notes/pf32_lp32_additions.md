# PF32 additions: lp32-5 and lp32-10, four strains

**Date:** 2026-11-13
**Context:** Phase 6 benchmark round 1 (`notes/phase6_benchmark_v1.md`) found that
every one of its remaining 6 major-family misses traced to the same cause:
`lp32-5`/`lp32-10` had **zero** PF32 reference coverage at all, so PF32's blastx
fell back to a spurious cross-family `cp32-*` hit. This follows the same
methodology `pf32_afzelii_additions.md` already used for a different gap.

## Scope and a real data-scarcity limitation

`lp32-5` and `lp32-10` are rare: only 2 and 4 WP references exist for them in
the entire 1161-reference pool (`CA443`/`HO14` for lp32-5; `NT24`/`Prm7564-11`/
`PBes`/`PKo` for lp32-10). That matters for how this addition can honestly be
validated: because the new PF32 sequences come from these exact same strains,
re-testing those strains against a pool that now includes their own sequence
would be circular (the same self-match leakage the Phase 3/6 held-out testing
was careful to avoid). **This addition is validated by self-consistency only**
(does each contig now correctly blastx-match its own just-added PF32 entry),
not by a genuine held-out accuracy improvement — there isn't a third,
independent lp32-5/lp32-10 strain in the pool to test against without reusing
one of the four just added.

## What was done

Fetched fresh GenBank records for all 6 WP accessions carrying these two
families and extracted CDS features matching `partition|ParA|plasmid.partition`
in product/gene/note, filtered to the same 230-290 aa window
`pf32_afzelii_additions.md` established (full-length ParA ATPase vs. its
shorter BpaB/ParB-family partner).

| Accession | Strain | Family | Result |
|---|---|---|---|
| CP179434.1 | CA443 | lp32-5 | Added (XPC91284.1, 251 aa) |
| CP179488.1 | HO14 | lp32-5 | Added (XPC97994.1, 251 aa) |
| CP119349.1 | PBes | lp32-10 | Added (WZL54786.1, 251 aa) |
| CP002948.1 | PKo | lp32-10 | Added (AEL70559.1, 251 aa) |
| CP059019.1 | NT24 | lp32-10 | **Not added** -- GenBank record has zero CDS annotations at all (an unannotated deposit, not just missing this one gene) |
| JACFAP010000017.1 | Prm7564-11 | lp32-10 | **Not added**, same reason -- also the strain already known (Phase 3) to be a draft/fragmentary WGS assembly |

**4 sequences added** to the live PF32 BLAST database (146 -> 150 references),
rebuilt with `-parse_seqids` (matching `new_db/rebuild_database.sh`'s own
flags). Matching rows appended to `src/plasmid_caller/db/reference_taxa.tsv`.

## Verification

Ran the real CLI against each of the 4 added strains' own contigs:
`CA443`, `PBes`, and `PKo` now blastx-match their own just-added PF32 entry
cleanly, resolving to `lp32-5`/`lp32-10` via PF32 instead of falling back to a
cross-family `cp32-*` guess. `HO14`'s contig also now calls PF32 `lp32-5`
correctly, but PF32 additionally finds a second, weaker locus elsewhere on
that same contig (a `cp32-5`-like hit), flagged as a multiple-loci/fusion case
by the pipeline -- not investigated further here; a real, separate question
about that contig's own structure, not about whether this addition worked.

## What's still open

`NT24` (bavariensis) and `Prm7564-11` (bavariensis) remain without PF32
coverage for their own `lp32-10` copy -- closing that gap would need a
different approach (ORF-calling or a direct blastx self-discovery against the
nucleotide sequence, since there's no existing annotation to extract from),
out of scope for this pass.
