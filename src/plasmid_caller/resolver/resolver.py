"""Phase 5: a modular resolver that consumes EvidenceRecords (the legacy
pf32/wp pair plus whichever Phase 4 evidence generators ran) and produces
one Classification -- deterministic rules only, per the development plan
("initially use clear deterministic rules rather than arbitrary weighted
scores or a machine-learning classifier").

Per the plan's guardrails:
- Identity (major_family/subfamily) comes from PF32/WP only. Gene content
  and synteny are correlated sequence-based signals, not independent votes
  (per the plan's explicit warning against double-counting them), so they
  never change major_family/subfamily here -- that cross-check is scoped
  out of v1 entirely (see NOT IMPLEMENTED below), not silently attempted.
- Synteny's own grade DOES feed structural_variant directly: it's a
  dedicated structural signal (order/orientation of the partition_block
  genes), not an identity vote.
- Unlike the legacy decide_call(), which always prefers PF32 silently when
  both PF32 and WP pass their own thresholds, this resolver explicitly
  checks whether they actually agree. A real disagreement is reported as
  uncertainty="ambiguous", not hidden behind a hardcoded priority -- this is
  the resolver's one deliberate, explained divergence from legacy behavior,
  matching Phase 5's own acceptance criteria ("the new resolver reports
  differences and why they occurred").
- Completeness, terminal, circularization, and gene-content evidence are
  NOT referenced in supporting/contradicting_evidence_ids here: per
  guardrail #2, completeness is an independent observation from identity,
  queried separately by sequence_id, not folded into the Classification
  that decides family/structure.

NOT IMPLEMENTED (deliberately deferred, not attempted): cross-checking the
PF32/WP identity call against gene_content's own target_reference_id
(e.g. a partition_block hit named "..._lp54_PF02890_X" naming a different
family than the WP call) as corroborating/contradicting evidence. This is a
real, useful future signal, but needs careful thought about how to compare
a gene-content hint (always a single specific B31-anchored family) against
a possibly-ambiguous or non-B31 WP/PF32 call without introducing new
guesswork -- left for a follow-up round of Phase 5, not attempted here.
"""
import re
from collections import defaultdict

from ..models import Classification, new_id
from ..references.inventory import is_compound_label
from ..scoring import CHROMOSOME_MIN_BP

RESOLVER_VERSION = "resolver-v2"

_FAMILY_PATTERN = re.compile(r"^(?P<prefix>lp|cp)(?P<number>\d+)(-(?P<variant>.+))?$", re.IGNORECASE)

_SYNTENY_METHODS = ("synteny_partition_block_blast", "synteny_partition_block_annotation")


def parse_family_name(name: str | None) -> tuple[str | None, str | None]:
    """(major_family, subfamily) from an established WP/PF32 call string.

    "lp28" is a major family; "lp28-1" is a subfamily of it (the
    development plan's own example) -- a name with no numbered subfamily
    suffix (e.g. "lp54") is a singleton family with no subfamily
    distinction in nature, so subfamily stays None rather than duplicating
    major_family. A compound ambiguous label (see
    references/inventory.py's is_compound_label -- "cp32-1+5", or the same
    ambiguity written with dashes, "cp32-5-1") or anything not matching the
    established lp/cp/chromosome naming convention returns (None, None) --
    the caller decides what that means for uncertainty, this function only
    ever parses, never guesses.
    """
    if not name:
        return None, None
    if name.lower() == "chromosome":
        return "chromosome", None
    if is_compound_label(name):
        return None, None
    match = _FAMILY_PATTERN.match(name)
    if not match:
        return None, None
    major = f"{match.group('prefix').lower()}{match.group('number')}"
    subfamily = name if match.group("variant") else None
    return major, subfamily


def _first_or_none(evidence_list):
    """The legacy pf32/wp adapter emits exactly one EvidenceRecord per
    method per contig (the pipeline's own already-chosen best hit) -- this
    just guards against the list being empty."""
    return evidence_list[0] if evidence_list else None


def _effective_pf32_call(pf32):
    """(name, is_fusion) -- scoring.py's own _concat_pf32 joins DISTINCT
    family names found at separate PF32 loci with ":::" (a genuine
    cross-family fusion), but when every locus named the SAME family it
    instead returns that one name with a trailing "*" marker (just more
    than one PF32-like hit for a family already agreed on -- not a
    fusion). Conflating these was a real bug, caught by the Phase 6
    benchmark: it produced literal major_family values like "lp25*"
    instead of resolving the real, agreed-on family name.
    """
    if pf32 is None:
        return None, False
    if not pf32.metrics.get("multiple_loci"):
        return pf32.metrics.get("plasmid_name"), False
    concat = pf32.metrics.get("concat_call") or pf32.metrics.get("plasmid_name")
    if concat and ":::" in concat:
        return concat, True
    return (concat or "").rstrip("*") or pf32.metrics.get("plasmid_name"), False


def _resolve_identity(pf32, wp):
    """(major_family, subfamily, supporting_ids, contradicting_ids,
    uncertainty, rule) from the pf32/wp EvidenceRecord pair alone."""
    pf32_name, pf32_is_fusion = _effective_pf32_call(pf32)
    wp_name = wp.metrics.get("plasmid_name") if wp else None
    pf32_ok = pf32 is not None and pf32.status == "hit"
    wp_ok = wp is not None and wp.status == "hit"

    if pf32_is_fusion:
        major, sub = parse_family_name(pf32_name)
        return (major or pf32_name, sub, [pf32.id], [], None,
                "PF32 found hits at separate loci naming different families; the call joins them as a "
                "fusion.", "fusion")

    if not pf32_ok and not wp_ok:
        contradicting = [e.id for e in (pf32, wp) if e is not None]
        return None, None, [], contradicting, "unclassified", \
            "Neither PF32 nor WP passed its own validity threshold.", None

    if pf32_ok and not wp_ok:
        major, sub = parse_family_name(pf32_name)
        return major, sub, [pf32.id], [], None, "PF32 passed and WP did not.", None

    if wp_ok and not pf32_ok:
        major, sub = parse_family_name(wp_name)
        return major, sub, [wp.id], [], None, "WP passed and PF32 did not.", None

    # Both passed.
    pf32_major, pf32_sub = parse_family_name(pf32_name)
    wp_major, wp_sub = parse_family_name(wp_name)

    if pf32_major == "chromosome" and wp_major != "chromosome":
        return wp_major, wp_sub, [wp.id], [pf32.id], None, (
            "PF32 hit a chromosomal ParA, which plasmids can carry without being chromosomal "
            "themselves, so the passing WP hit decides."), None

    if pf32_major is not None and pf32_major == wp_major and pf32_sub == wp_sub:
        return pf32_major, pf32_sub, [pf32.id, wp.id], [], None, "PF32 and WP agree.", None

    return pf32_major, pf32_sub, [pf32.id], [wp.id], "ambiguous", (
        f"PF32 ({pf32_name!r}) and WP ({wp_name!r}) disagree; PF32 is preferred by established "
        "priority, but this call is flagged ambiguous rather than silently resolved."), None


def resolve_classification(evidence_records, *, analysis_run_id: str, sequence_record) -> Classification:
    """Resolve one Classification for `sequence_record` from its own
    EvidenceRecords. `evidence_records` should all share sequence_record.id
    (the caller's responsibility -- this function doesn't filter)."""
    by_method = defaultdict(list)
    for e in evidence_records:
        by_method[e.method].append(e)

    pf32 = _first_or_none(by_method.get("pf32", []))
    wp = _first_or_none(by_method.get("wp", []))

    # A contig this large is very likely a real chromosome fragment even if
    # a small, spurious plasmid-gene hit would otherwise win -- mirrors
    # legacy decide_call()'s own CHROMOSOME_MIN_BP safeguard exactly, since
    # this is a size-based sanity check, not a correlated-evidence voting
    # question the rest of this module's guardrails are about.
    if sequence_record.length >= CHROMOSOME_MIN_BP:
        pf32_is_chromosome = pf32 is not None and pf32.status == "hit" \
            and (pf32.metrics.get("plasmid_name") or "").lower() == "chromosome"
        wp_is_chromosome = wp is not None and wp.status == "hit" \
            and (wp.metrics.get("plasmid_name") or "").lower() == "chromosome"
        if pf32_is_chromosome or wp_is_chromosome:
            winner = pf32 if pf32_is_chromosome else wp
            major, subfamily, supporting, contradicting, uncertainty, rule, structural_variant = (
                "chromosome", None, [winner.id], [], None,
                f"Contig is at least {CHROMOSOME_MIN_BP:,} bp and has a passing chromosome hit.", None)
        else:
            wp_name = wp.metrics.get("plasmid_name") if wp else None
            major, subfamily = parse_family_name(wp_name)
            supporting = [wp.id] if wp else []
            contradicting, uncertainty, structural_variant = [], None, None
            rule = (f"Contig is at least {CHROMOSOME_MIN_BP:,} bp with no passing chromosome hit, "
                    "so WP decides.")
    else:
        major, subfamily, supporting, contradicting, uncertainty, rule, structural_variant = \
            _resolve_identity(pf32, wp)

    rule_parts = [rule]
    for method in _SYNTENY_METHODS:
        for e in by_method.get(method, []):
            grade = e.metrics.get("grade")
            if grade == "rearranged" and structural_variant is None:
                structural_variant = "rearrangement"
                rule_parts.append(f"{method} found the partition_block genes out of canonical "
                                   "order/orientation or strand, suggesting a real rearrangement.")
                supporting.append(e.id)
            elif grade == "collinear":
                supporting.append(e.id)

    return Classification(
        id=new_id("cls"),
        analysis_run_id=analysis_run_id,
        sequence_id=sequence_record.id,
        assembly_id=sequence_record.assembly_id or "",
        contig_id=sequence_record.contig_id or "",
        major_family=major,
        subfamily=subfamily,
        structural_variant=structural_variant,
        decision_rule=" ".join(rule_parts),
        resolver_version=RESOLVER_VERSION,
        uncertainty=uncertainty,
        supporting_evidence_ids=supporting,
        contradicting_evidence_ids=contradicting,
    )
