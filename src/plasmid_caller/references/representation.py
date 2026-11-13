"""Phase 3 Part D: select which WP reference(s) actually represent each
family, from Part C's tiered pool.

Per the plan: prefer complete, validated references, but select potentially
MULTIPLE representatives per family to preserve genospecies diversity --
not a single farthest-first or length-based pick that would favor an
unusual fragment over a biologically useful representative. Concretely:
within each family, tiers are ranked (A > B > C > D) PER GENOSPECIES, not
family-wide -- a family stuck at Tier C because no FASTA-only circular
evidence exists for anyone, per completeness_survey.py, still gets real
representatives chosen from its own best tier, and a genospecies whose own
best candidate only reaches Tier B is NOT excluded just because some OTHER
genospecies in the same family reached Tier A (an earlier version of this
function computed one best_tier across the whole family and did exactly
that -- see the fix below for how a real held-out test caught it). Within
each genospecies's own best tier, up to `max_per_genospecies` representatives
are kept, longest first -- used only as a tiebreak among otherwise-equal
candidates, never as the primary selection criterion, per the plan's own
guardrail that length alone proves nothing.

max_per_genospecies > 1 is NOT a cosmetic knob: an earlier version of this
module kept exactly one representative per genospecies and was tested
directly against a real genome (the bundled B31 test assembly) by building
an actual reduced BLAST db from its selection and comparing classification
output against the full 1161-reference pool. Result: 7 of 22 contigs (32%)
got a different or badly degraded WP call, concentrated in cp32-* paralogs
(mean coverage dropped from ~100% to ~91%, with two cases collapsing to
16% and 52% coverage). Root cause: cp32-family plasmids are extremely
similar to EACH OTHER (see gene_content.py's own partition_block
background), so a single same-genospecies representative per family isn't
enough to reliably out-score a different, near-identical paralog in
whole-plasmid BLAST -- the specific strain-level match that would break the
tie correctly can get discarded.

The default below (8) was picked by sweeping N against that same real-genome
comparison: mismatches dropped 7 (N=1) -> 6 (N=2) -> 3 (N=3) -> 3 (N=5) ->
2 (N=8) -> 2 (N=15), i.e. N=8 (660 refs) captures nearly all of the
achievable benefit; N=15 (741 refs, nearly half the full 1161-reference
pool) buys essentially nothing further.

FOLLOW-UP FIX, found by a real held-out cross-genospecies test: the 2
B31-specific mismatches above (lp28-1, lp56) turned out to share a root
cause with a much bigger, previously-hidden problem. Both are Tier D (one
resolved terminus, one genuinely absent), and this module's family-wide
best_tier meant NO genospecies could ever select a Tier D/B/C candidate
once ANY genospecies in the family reached Tier A -- not just for B31
specifically. A held-out test against 3 genuinely novel genospecies
(none in either reference pool during the test) found this was the EXACT
cause of every single newly-introduced misclassification: the true
best-matching strain was always excluded by this same family-wide rule,
not by max_per_genospecies being too small. Fixed two things together:
(1) completeness_survey.py no longer grades "one resolved + one absent"
terminus the same as a confirmed defect (see that module), and (2) best_tier
here is now computed PER GENOSPECIES, not family-wide (see the code below).
Together these closed the gap entirely on the held-out test: 10/52 wrong
with the reduced set vs. 11/52 wrong with the full pool minus the held-out
strain itself (i.e. the reduced set was, if anything, marginally BETTER,
mostly because it never returns an unresolved compound "+" label). B31's
own lp28-1/lp56 mismatches specifically persist even after both fixes --
confirmed this is because burgdorferi itself has OTHER Tier A candidates
for both families, so B31's own Tier D entries still correctly lose on
their own genospecies's merits, not a rule bug. The remaining ~21% baseline
error rate (11/52) is pre-existing cp32-/lp28-paralog confusion inherent to
whole-plasmid BLAST on these near-identical subtypes, present even with
nearly the full reference pool -- not something reference curation alone
can fix (see gene_content.py/synteny.py for the Pfam-based alternative
signal this project built specifically because of that limitation).

Deliberately NOT attempted here: distinguishing genuine "known organizational
variants" or "distinct gene content and syntenic arrangements" within one
(family, genospecies, tier) group -- that needs real pairwise sequence/
structure comparison among candidates, not a selection rule over existing
metadata.

Compound ambiguous labels ("cp32-1+5", from Part A) are excluded from every
family group entirely -- they don't have one resolved family to represent,
and are reported separately, still pending the kind of per-case identity
review new_db/pf32_name_corrections.tsv already does for analogous PF32
cases.
"""
import collections

from .inventory import is_compound_label

TIER_RANK = {"A": 0, "B": 1, "C": 2, "D": 3}
DEFAULT_MAX_PER_GENOSPECIES = 8


def build_family_manifest(tiered_references, *, max_per_genospecies: int = DEFAULT_MAX_PER_GENOSPECIES):
    """(manifest, ambiguous) --

    manifest: {family_name: {"selected": [ReferenceRecord, ...],
                              "excluded": [(ReferenceRecord, reason), ...]}}
    ambiguous: [(ReferenceRecord, reason), ...] -- compound-labeled
    references, excluded from every family group (see module docstring).
    """
    ambiguous = [(r, f"compound unresolved family label {r.name!r} -- needs identity review "
                      "before it can represent any specific family")
                 for r in tiered_references if is_compound_label(r.name)]

    by_family = collections.defaultdict(list)
    for ref in tiered_references:
        if not is_compound_label(ref.name):
            by_family[ref.name].append(ref)

    manifest = {}
    for family, candidates in by_family.items():
        by_genospecies = collections.defaultdict(list)
        for c in candidates:
            by_genospecies[c.genospecies].append(c)

        selected, excluded = [], []
        for genospecies, group in by_genospecies.items():
            # Best tier is per (family, genospecies), NOT family-wide: an
            # earlier version of this function computed one best_tier across
            # every genospecies in the family, which meant a genospecies
            # whose own best candidate was Tier B got ZERO representation
            # whenever some OTHER genospecies reached Tier A -- directly
            # undermining the diversity this function exists to preserve.
            # Confirmed by a real held-out cross-genospecies test: fixing
            # completeness_survey.py's asymmetric-terminus harshness (see
            # that module) had no effect at all on real misclassifications
            # until this was fixed too, because the family-wide rule kept
            # discarding the newly-upgraded Tier B candidates anyway.
            best_tier = min((c.quality_tier for c in group), key=lambda t: TIER_RANK[t])
            at_best_tier = [c for c in group if c.quality_tier == best_tier]
            for c in group:
                if c.quality_tier != best_tier:
                    excluded.append((c, f"lower tier ({c.quality_tier}) than this genospecies's own best "
                                          f"available tier for {family!r} ({best_tier})"))
            if not at_best_tier:
                continue
            at_best_tier.sort(key=lambda r: (-(r.length or 0), r.id))
            chosen, rest = at_best_tier[:max_per_genospecies], at_best_tier[max_per_genospecies:]
            selected.extend(chosen)
            for c in rest:
                excluded.append((c, f"already have {max_per_genospecies} representative(s) for "
                                      f"genospecies {genospecies!r} at tier {best_tier}, each longer "
                                      f"than {c.id}"))

        selected.sort(key=lambda r: (r.genospecies or "", -(r.length or 0), r.id))
        manifest[family] = {"selected": selected, "excluded": excluded}
    return manifest, ambiguous
