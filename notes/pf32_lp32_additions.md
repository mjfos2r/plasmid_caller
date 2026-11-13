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
| CP059019.1 | NT24 | lp32-10 | Added via blastx self-discovery (see below), not CDS extraction |
| JACFAP010000017.1 | Prm7564-11 | lp32-10 | Added via blastx self-discovery (see below), not CDS extraction |

**4 sequences added** to the live PF32 BLAST database (146 -> 150 references),
rebuilt with `-parse_seqids` (matching `new_db/rebuild_database.sh`'s own
flags). Matching rows appended to `src/plasmid_caller/db/reference_taxa.tsv`.

### NT24 and Prm7564-11: no annotation to extract, so blastx self-discovery instead

Both accessions' GenBank deposits have **zero CDS annotations at all** --
nothing to keyword-match against. Since the other 4 additions had just gone
into the pf32 pool, blastx-ing each of these two nucleotide sequences against
the now-150-entry pool found an immediate, strong, unambiguous hit (98.4-98.8%
identity, exact 251-codon alignment, consistent frame across every top hit).
Extracted and translated the nucleotide region at the HSP's own query
coordinates and reading frame directly (not reusing the alignment's own
boundaries blindly): both translate cleanly to exactly 251 aa, start with M,
zero internal stop codons -- the same sanity checks a real annotation would
have to pass. Added as `NT24_lp32-10_ParA_CP059019.1` and
`Prm7564-11_lp32-10_ParA_JACFAP010000017.1` (146 -> 150 -> **152** references
in total for this note's two rounds of additions).

## Verification

Ran the real CLI against each of the 4 added strains' own contigs:
`CA443`, `PBes`, and `PKo` now blastx-match their own just-added PF32 entry
cleanly, resolving to `lp32-5`/`lp32-10` via PF32 instead of falling back to a
cross-family `cp32-*` guess. `HO14`'s contig also now calls PF32 `lp32-5`
correctly, but PF32 additionally finds a second, weaker locus elsewhere on
that same contig (a `cp32-5`-like hit), flagged as a multiple-loci/fusion case
by the pipeline -- not investigated further here; a real, separate question
about that contig's own structure, not about whether this addition worked.

Confirmed `NT24` and `Prm7564-11` the same way: both now resolve to `lp32-10`
via PF32 cleanly against the real CLI, self-consistency only (same scarcity
caveat as above -- `lp32-10` now has PF32 coverage from all 4 of its known
strains, so there's no independent one left to validate against).

## What's still open

Nothing for `lp32-5`/`lp32-10` specifically -- all 6 known WP strains for
these two families now have PF32 coverage. The benchmark's own PF32-side
held-out exclusion had a separate, more general latent bug (matched on an
always-empty `strain` column, so it excluded nothing for ANY strain, not
just these) -- fixed separately, see the commit introducing
`held_out_accessions`'s id-prefix matching.
