"""Phase 3 Part C: quality tiers (A-D) for WP references, combining Part A's
identity-ambiguity flag with Part B's real completeness/topology signal,
plus one length-based fragment screen.

Scope: this assigns each WP reference's tier independently, from only its
own completeness level, identity confidence, and length relative to its own
named family's peers. It deliberately does NOT yet implement the plan's
"longest credible available representative of an underrepresented type"
cross-reference selection -- that needs Part D's job (choosing which
references across a whole family group are kept/promoted relative to each
other), not a per-reference rule. Concretely: every "unresolved"-
completeness reference (today, every circular-named WP reference -- no
FASTA-only circular evidence exists for anyone, see completeness_survey.py)
lands at Tier C here, full stop; Part D is where any further promotion/
demotion among those candidates based on family representation would
happen.

PF32 references are out of scope here entirely: Part B's completeness
methodology (telomere/terminal evidence) is inherently about whole-replicon
topology, which doesn't apply to a single-gene protein fragment. Tiering a
PF32 reference the same way would misleadingly imply a completeness
judgment we have no actual basis for.

Length-fragment screen: a reference's length vs. the median length of every
other unambiguously-named reference sharing its exact family label (cp26,
lp54, ...), only when that family has >=MIN_PEER_GROUP_SIZE members (fewer
isn't a meaningful peer comparison). Checked against the real pool before
picking the threshold: of 1109 references in a >=3-member family group,
exactly 25 sit below half their family's own median length -- a small,
clearly-separated outlier set (e.g. one cp32-9 reference at 5.5kb vs that
family's 30.6kb median), not noise from an overly aggressive cutoff. Used
only as a NEGATIVE screen (a red flag for likely fragmentation), never as
positive proof of completeness -- per the plan's own guardrail that length
alone proves nothing.
"""
import dataclasses
import statistics

from .inventory import is_compound_label

MIN_PEER_GROUP_SIZE = 3
FRAGMENT_LENGTH_RATIO = 0.5  # below this fraction of the family's own median length


def family_peer_medians(references, *, min_group_size: int = MIN_PEER_GROUP_SIZE) -> dict:
    """family name -> median length, for every unambiguously-named family
    with at least `min_group_size` members. A compound ambiguous label
    (see inventory.is_compound_label) has no single peer group to compare
    against."""
    groups: dict[str, list[int]] = {}
    for ref in references:
        if is_compound_label(ref.name) or ref.length is None:
            continue
        groups.setdefault(ref.name, []).append(ref.length)
    return {name: statistics.median(lengths) for name, lengths in groups.items()
            if len(lengths) >= min_group_size}


def _tier_and_reason(ref, *, completeness_level: str | None, peer_medians: dict) -> tuple[str, str]:
    is_ambiguous = is_compound_label(ref.name)
    median = None if is_ambiguous else peer_medians.get(ref.name)
    if median is not None and ref.length is not None and ref.length < FRAGMENT_LENGTH_RATIO * median:
        return "D", (f"length {ref.length} is under {FRAGMENT_LENGTH_RATIO:.0%} of {ref.name}'s own "
                      f"peer median ({median:.0f}) -- likely fragment or misassembly")
    if is_ambiguous:
        return "C", f"compound unresolved family label {ref.name!r} -- identity itself unconfirmed"
    if completeness_level == "supported_complete":
        return "A", "both termini independently resolved"
    if completeness_level == "likely_complete":
        return "B", "one terminus resolved, the other inconclusive (not contradicted)"
    if completeness_level == "partial":
        return "D", "real terminal evidence of a defect (a mis-sited or missing telomere)"
    return "C", "completeness unresolved -- no FASTA-only signal available (circular topology, or untested termini)"


def assign_quality_tiers(references, completeness_by_id: dict):
    """[(ReferenceRecord with quality_tier/tier_rationale set), ...] for every
    WP reference in `references` (non-WP references are skipped -- see
    module docstring).

    `completeness_by_id`: accession -> completeness level string
    ("supported_complete"/"likely_complete"/"partial"/"unresolved"), e.g.
    straight from completeness_survey.assess_reference_completeness()'s
    "level" field. A WP reference missing from this dict (no sequence was
    available to assess) is treated the same as "unresolved".
    """
    wp_refs = [r for r in references if r.source_db == "wp"]
    peer_medians = family_peer_medians(wp_refs)
    tiered = []
    for ref in wp_refs:
        level = completeness_by_id.get(ref.id)
        tier, reason = _tier_and_reason(ref, completeness_level=level, peer_medians=peer_medians)
        tiered.append(dataclasses.replace(ref, quality_tier=tier, tier_rationale=reason))
    return tiered
