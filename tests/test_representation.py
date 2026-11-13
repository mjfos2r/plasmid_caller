"""Tests for Phase 3 Part D family representation selection, validated
against the real, currently-installed WP reference pool plus Part B/C's
real completeness and tiering -- not synthetic fixtures, except for one
targeted tie-break check.
"""
import dataclasses

import pytest

from plasmid_caller.references.completeness_survey import assess_reference_completeness, wp_reference_sequences
from plasmid_caller.references.inventory import build_wp_reference_records
from plasmid_caller.references.quality_tiers import assign_quality_tiers
from plasmid_caller.references.representation import build_family_manifest


@pytest.fixture(scope="module")
def tiered():
    refs = build_wp_reference_records()
    seqs = wp_reference_sequences()
    completeness = assess_reference_completeness(refs, seqs, analysis_run_id="t")
    completeness_by_id = {acc: v["level"] for acc, v in completeness.items()}
    return assign_quality_tiers(refs, completeness_by_id)


@pytest.fixture(scope="module")
def manifest_and_ambiguous(tiered):
    return build_family_manifest(tiered)


def test_every_tiered_reference_is_accounted_for_exactly_once(tiered, manifest_and_ambiguous):
    manifest, ambiguous = manifest_and_ambiguous
    total_selected = sum(len(v["selected"]) for v in manifest.values())
    total_excluded = sum(len(v["excluded"]) for v in manifest.values())
    assert total_selected + total_excluded + len(ambiguous) == len(tiered)

    all_ids = set()
    for v in manifest.values():
        for r in v["selected"]:
            assert r.id not in all_ids
            all_ids.add(r.id)
        for r, _reason in v["excluded"]:
            assert r.id not in all_ids
            all_ids.add(r.id)
    for r, _reason in ambiguous:
        assert r.id not in all_ids
        all_ids.add(r.id)
    assert all_ids == {r.id for r in tiered}


def test_lp54_selects_one_tier_a_representative_per_genospecies(manifest_and_ambiguous):
    manifest, _ = manifest_and_ambiguous
    lp54 = manifest["lp54"]
    genospecies = [r.genospecies for r in lp54["selected"]]

    assert all(r.quality_tier == "A" for r in lp54["selected"])
    assert len(genospecies) == len(set(genospecies))  # no genospecies duplicated
    assert len(lp54["selected"]) > 10  # real diversity, not collapsed to one


def test_lp54_excludes_lower_tier_candidates_with_a_reason(manifest_and_ambiguous):
    manifest, _ = manifest_and_ambiguous
    lp54 = manifest["lp54"]
    assert lp54["excluded"]
    for ref, reason in lp54["excluded"]:
        assert ref.quality_tier != "A" or "which is longer" in reason


def test_circular_family_still_selects_from_its_own_best_available_tier(manifest_and_ambiguous):
    """cp26 is circular, so completeness is always "unresolved" (Tier C) for
    EVERY cp26 reference -- the family must still get real, diverse
    representation from that tier rather than being dropped or silently
    waiting for a tier it can structurally never reach."""
    manifest, _ = manifest_and_ambiguous
    cp26 = manifest["cp26"]
    assert cp26["selected"]
    assert all(r.quality_tier == "C" for r in cp26["selected"])
    genospecies = [r.genospecies for r in cp26["selected"]]
    assert len(genospecies) == len(set(genospecies))


def test_compound_ambiguous_labels_are_excluded_from_every_family(manifest_and_ambiguous):
    manifest, ambiguous = manifest_and_ambiguous
    ambiguous_ids = {r.id for r, _ in ambiguous}
    assert "CP019756.1" in ambiguous_ids  # cp32-5+1, seen directly in Part C's own tests
    for ref, reason in ambiguous:
        assert "+" in ref.name
        assert "identity review" in reason
    all_family_ids = {r.id for v in manifest.values() for r in v["selected"] + [x for x, _ in v["excluded"]]}
    assert ambiguous_ids.isdisjoint(all_family_ids)


def test_tie_break_within_same_tier_and_genospecies_prefers_longer(tiered):
    """A synthetic, controlled case: two references that would otherwise tie
    (same family, same genospecies, same tier) -- the longer one must win,
    and the shorter one's exclusion reason must say so explicitly."""
    base = next(r for r in tiered if r.name == "lp54" and r.quality_tier == "A")
    longer = dataclasses.replace(base, id="SYNTH_LONG.1", length=(base.length or 0) + 10000)
    shorter = dataclasses.replace(base, id="SYNTH_SHORT.1", length=100)

    manifest, _ = build_family_manifest([longer, shorter])
    lp54 = manifest["lp54"]

    assert [r.id for r in lp54["selected"]] == ["SYNTH_LONG.1"]
    [(excluded_ref, reason)] = lp54["excluded"]
    assert excluded_ref.id == "SYNTH_SHORT.1"
    assert "SYNTH_LONG.1" in reason and "which is longer" in reason
