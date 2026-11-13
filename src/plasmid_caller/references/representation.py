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
from its own best tier, not silently dropped). Within that best tier, ONE
representative is kept per genospecies present there, so a family with
members from three genospecies at its best tier gets (up to) three selected
representatives, not one. A tie within the same (tier, genospecies) group
is broken by length, longest first -- used only as a tiebreak among
otherwise-equal candidates, never as the primary criterion, per the plan's
own guardrail that length alone proves nothing.

Deliberately NOT attempted here: distinguishing genuine "known organizational
variants" or "distinct gene content and syntenic arrangements" within one
(family, genospecies, tier) group -- that needs real pairwise sequence/
structure comparison among candidates, not a selection rule over existing
metadata. A family's richer internal diversity beyond genospecies is a real
gap this pass doesn't close; it only prevents genospecies diversity from
being silently collapsed to one representative.

Compound ambiguous labels ("cp32-1+5", from Part A) are excluded from every
family group entirely -- they don't have one resolved family to represent,
and are reported separately, still pending the kind of per-case identity
review new_db/pf32_name_corrections.tsv already does for analogous PF32
cases.
"""
import collections

TIER_RANK = {"A": 0, "B": 1, "C": 2, "D": 3}


def build_family_manifest(tiered_references):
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
            chosen = at_best_tier[0]
            selected.append(chosen)
            for c in at_best_tier[1:]:
                excluded.append((c, f"same genospecies ({genospecies!r}) and tier ({best_tier}) as "
                                      f"{chosen.id}, which is longer"))

        selected.sort(key=lambda r: (r.genospecies or "", r.id))
        manifest[family] = {"selected": selected, "excluded": excluded}
    return manifest, ambiguous
