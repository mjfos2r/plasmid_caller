"""Tests for Phase 3 Part C quality-tier assignment, validated against the
real, currently-installed WP reference pool and Part B's real completeness
survey -- not synthetic fixtures.
"""
import pytest

from plasmid_caller.references.completeness_survey import assess_reference_completeness, wp_reference_sequences
from plasmid_caller.references.inventory import build_pf32_reference_records, build_wp_reference_records
from plasmid_caller.references.quality_tiers import (
    FRAGMENT_LENGTH_RATIO,
    MIN_PEER_GROUP_SIZE,
    assign_quality_tiers,
    family_peer_medians,
)


@pytest.fixture(scope="module")
def wp_refs():
    return build_wp_reference_records()


@pytest.fixture(scope="module")
def completeness_by_id(wp_refs):
    seqs = wp_reference_sequences()
    results = assess_reference_completeness(wp_refs, seqs, analysis_run_id="t")
    return {acc: v["level"] for acc, v in results.items()}


@pytest.fixture(scope="module")
def tiered(wp_refs, completeness_by_id):
    return {r.id: r for r in assign_quality_tiers(wp_refs, completeness_by_id)}


def test_family_peer_medians_excludes_small_and_ambiguous_groups(wp_refs):
    medians = family_peer_medians(wp_refs)
    assert medians["cp26"] == pytest.approx(26526, abs=200)
    assert "lp5" not in medians  # only 2 members, below MIN_PEER_GROUP_SIZE
    assert all("+" not in name for name in medians)


def test_every_wp_reference_is_tiered_and_round_trips(tiered, wp_refs):
    assert len(tiered) == len(wp_refs)
    for ref in tiered.values():
        assert ref.quality_tier in {"A", "B", "C", "D"}
        assert ref.tier_rationale
        assert type(ref).from_json(ref.to_json()) == ref


def test_pf32_references_are_never_tiered(wp_refs, completeness_by_id):
    pf32_refs = build_pf32_reference_records()
    mixed = wp_refs + pf32_refs
    tiered = assign_quality_tiers(mixed, completeness_by_id)
    assert all(r.source_db == "wp" for r in tiered)
    assert len(tiered) == len(wp_refs)


def test_supported_complete_linear_reference_is_tier_a(tiered):
    """CP124099.1: NE_5261's own lp54 -- confirmed supported_complete directly
    against the real survey before writing this test."""
    ref = tiered["CP124099.1"]
    assert ref.quality_tier == "A"
    assert "termini" in ref.tier_rationale


def test_circular_reference_with_no_fragment_flag_is_tier_c(tiered):
    """CP124097.1: NE_5261's own cp26 -- circular, so completeness is
    honestly "unresolved"; not a length outlier, so it isn't demoted to D."""
    ref = tiered["CP124097.1"]
    assert ref.quality_tier == "C"
    assert "unresolved" in ref.tier_rationale


def test_known_draft_fragment_is_demoted_to_tier_d_by_length(tiered):
    """JACFAP010000016.1: a 5.5kb cp32-9 WGS contig -- its own NCBI title
    literally says "cp32-9-incomplete" (a SPAdes NODE_24 draft fragment),
    independently confirming the length-based fragment screen's call here
    (cp32-9's own peer median is ~30.6kb; this is ~18% of that)."""
    ref = tiered["JACFAP010000016.1"]
    assert ref.quality_tier == "D"
    assert "fragment" in ref.tier_rationale


def test_a_defect_found_by_terminal_evidence_is_tier_d(tiered):
    """CP019851.1 (lp17): a real terminal-evidence defect (not a length
    outlier) -- confirmed "partial" directly against the real survey."""
    ref = tiered["CP019851.1"]
    assert ref.quality_tier == "D"
    assert "defect" in ref.tier_rationale


def test_compound_ambiguous_label_is_tier_c_even_if_length_is_fine(tiered):
    """CP019756.1 (cp32-5+1): a normal-length reference whose own identity
    is unresolved -- capped at C regardless of completeness, since "preferred
    primary reference" (A/B) requires confidence in what the reference IS,
    not just that its sequence is complete."""
    ref = tiered["CP019756.1"]
    assert ref.quality_tier == "C"
    assert "identity" in ref.tier_rationale


def test_fragment_screen_overrides_an_otherwise_clean_identity(wp_refs):
    """A synthetic case: real completeness says supported_complete, but the
    length is an obvious outlier relative to real peers -- the fragment
    screen must win over the completeness-based tier."""
    ref = next(r for r in wp_refs if r.name == "lp54")
    import dataclasses
    tiny_lp54 = dataclasses.replace(ref, id="SYNTHETIC_TEST_ONLY.1", length=1000)
    tiered = assign_quality_tiers(wp_refs + [tiny_lp54], {tiny_lp54.id: "supported_complete"})
    result = {r.id: r for r in tiered}[tiny_lp54.id]
    assert result.quality_tier == "D"
    assert "fragment" in result.tier_rationale
