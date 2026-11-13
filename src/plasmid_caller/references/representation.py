"""Phase 3 Part D: select which WP reference(s) actually represent each
family, from Part C's tiered pool.

Per the plan: prefer complete, validated references, but select potentially
MULTIPLE representatives per family to preserve genospecies diversity --
not a single farthest-first or length-based pick that would favor an
unusual fragment over a biologically useful representative. Concretely:
within each family, every tier is ranked (A > B > C > D) and the pool is
restricted to the family's own best available tier (never fall back to a
worse tier just because a better one exists for a different family -- a
family stuck at Tier C because no FASTA-only circular evidence exists for
anyone, per completeness_survey.py, still gets real representatives chosen
from its own best tier, not silently dropped). Within that best tier, up to
`max_per_genospecies` representatives are kept per genospecies present
there, longest first -- used only as a tiebreak among otherwise-equal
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

KNOWN REMAINING LIMITATION, confirmed not fixable by raising N further: the
2 mismatches that persist at every N tested (B31's own lp28-1 and lp56) are
excluded for a DIFFERENT reason entirely -- this module only ever draws
from a family's single best available tier, and both of these specific,
otherwise excellent, long-standing references are Tier D (one genuinely
resolved terminus, one genuinely absent -- see quality_tiers.py) while
Tier A exists elsewhere in the same family from other strains. Since
burgdorferi is by far the most strain-rich genospecies, reaching down to
one specific Tier D entry would need an impractically large N. This is
really a Part C tier-harshness question (should "one resolved + one
confirmed-absent terminus" get the same Tier D as "both ends broken"?),
deliberately left open rather than reopening quality_tiers.py again this
session -- tracked in project memory, not implemented here.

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
                 for r in tiered_references if "+" in r.name]

    by_family = collections.defaultdict(list)
    for ref in tiered_references:
        if "+" not in ref.name:
            by_family[ref.name].append(ref)

    manifest = {}
    for family, candidates in by_family.items():
        best_tier = min((c.quality_tier for c in candidates), key=lambda t: TIER_RANK[t])
        by_genospecies = collections.defaultdict(list)
        for c in candidates:
            by_genospecies[c.genospecies].append(c)

        selected, excluded = [], []
        for genospecies, group in by_genospecies.items():
            at_best_tier = [c for c in group if c.quality_tier == best_tier]
            for c in group:
                if c.quality_tier != best_tier:
                    excluded.append((c, f"lower tier ({c.quality_tier}) than this family's best "
                                          f"available tier ({best_tier})"))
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
