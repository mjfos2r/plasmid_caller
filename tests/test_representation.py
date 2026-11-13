"""Tests for Phase 3 Part D family representation selection, validated
against the real, currently-installed WP reference pool plus Part B/C's
real completeness and tiering -- not synthetic fixtures, except for one
targeted tie-break check.
"""
import collections
import dataclasses

import pytest

from plasmid_caller.references.completeness_survey import assess_reference_completeness, wp_reference_sequences
from plasmid_caller.references.inventory import build_wp_reference_records, is_compound_label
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


def test_lp54_selects_up_to_n_representatives_per_genospecies(manifest_and_ambiguous):
    """max_per_genospecies defaults to 8 (see the module docstring's N sweep
    against a real genome): burgdorferi, the dominant genospecies, should
    hit that cap; rarer genospecies with fewer real candidates won't.

    Tier is picked PER GENOSPECIES, not family-wide: most lp54 genospecies
    reach Tier A, but garinii/japonica top out at Tier B -- they must still
    be represented from their own best tier, not excluded just because
    burgdorferi reaches A (that family-wide bug was confirmed, via a real
    held-out cross-genospecies test, to be the dominant cause of the
    reduced set's classification errors -- see representation.py)."""
    manifest, _ = manifest_and_ambiguous
    lp54 = manifest["lp54"]
    by_genospecies = collections.Counter(r.genospecies for r in lp54["selected"])
    tiers_by_genospecies = {r.genospecies: r.quality_tier for r in lp54["selected"]}

    assert all(count <= 8 for count in by_genospecies.values())
    assert by_genospecies["burgdorferi"] == 8  # real strain diversity hits the cap
    assert tiers_by_genospecies["burgdorferi"] == "A"
    assert tiers_by_genospecies["garinii"] == "B"  # represented from ITS OWN best tier, not excluded
    assert len(lp54["selected"]) > 20  # real diversity, well beyond one-per-genospecies


def test_lp54_excludes_lower_tier_and_over_cap_candidates_with_a_reason(manifest_and_ambiguous):
    manifest, _ = manifest_and_ambiguous
    lp54 = manifest["lp54"]
    assert lp54["excluded"]
    for ref, reason in lp54["excluded"]:
        assert ref.quality_tier != "A" or "already have" in reason


def test_circular_family_still_selects_from_its_own_best_available_tier(manifest_and_ambiguous):
    """cp26 is circular, so completeness is always "unresolved" (Tier C) for
    EVERY cp26 reference -- the family must still get real, diverse
    representation from that tier rather than being dropped or silently
    waiting for a tier it can structurally never reach."""
    manifest, _ = manifest_and_ambiguous
    cp26 = manifest["cp26"]
    assert cp26["selected"]
    assert all(r.quality_tier == "C" for r in cp26["selected"])
    by_genospecies = collections.Counter(r.genospecies for r in cp26["selected"])
    assert all(count <= 8 for count in by_genospecies.values())


def test_compound_ambiguous_labels_are_excluded_from_every_family(manifest_and_ambiguous):
    manifest, ambiguous = manifest_and_ambiguous
    ambiguous_ids = {r.id for r, _ in ambiguous}
    assert "CP019756.1" in ambiguous_ids  # cp32-5+1, seen directly in Part C's own tests
    for ref, reason in ambiguous:
        assert is_compound_label(ref.name)
        assert "identity review" in reason
    all_family_ids = {r.id for v in manifest.values() for r in v["selected"] + [x for x, _ in v["excluded"]]}
    assert ambiguous_ids.isdisjoint(all_family_ids)


def test_cap_keeps_the_longest_n_and_excludes_the_rest(tiered):
    """A synthetic, controlled case: more same-(family, genospecies, tier)
    candidates than max_per_genospecies allows -- only the longest N are
    kept, longest first, and the rest are excluded with a reason naming the
    cap."""
    base = next(r for r in tiered if r.name == "lp54" and r.quality_tier == "A")
    candidates = [dataclasses.replace(base, id=f"SYNTH_{i}.1", length=1000 * (10 - i)) for i in range(10)]

    manifest, _ = build_family_manifest(candidates, max_per_genospecies=3)
    lp54 = manifest["lp54"]

    assert [r.id for r in lp54["selected"]] == ["SYNTH_0.1", "SYNTH_1.1", "SYNTH_2.1"]
    excluded_ids = {ref.id for ref, _reason in lp54["excluded"]}
    assert excluded_ids == {f"SYNTH_{i}.1" for i in range(3, 10)}
    for _ref, reason in lp54["excluded"]:
        assert "already have 3 representative" in reason
