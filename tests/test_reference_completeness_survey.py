"""Tests for Phase 3 Part B reference completeness assessment, validated
against the real, currently-installed WP reference pool.
"""
import pytest

from plasmid_caller.references.completeness_survey import (
    assess_reference_completeness,
    topology_claim_for_wp_name,
    wp_reference_sequences,
)
from plasmid_caller.references.inventory import build_wp_reference_records


@pytest.fixture(scope="module")
def wp_refs():
    return build_wp_reference_records()


@pytest.fixture(scope="module")
def wp_seqs():
    return wp_reference_sequences()


@pytest.mark.parametrize("name, expected", [
    ("lp54", "linear"),
    ("lp28-1", "linear"),
    ("chromosome", "linear"),
    ("cp26", "circular"),
    ("cp32-9", "circular"),
    ("cp32-1+5", "circular"),  # a compound ambiguous call still shares one topology
])
def test_topology_claim_for_wp_name(name, expected):
    assert topology_claim_for_wp_name(name) == expected


def test_topology_claim_rejects_unrecognized_names():
    with pytest.raises(ValueError):
        topology_claim_for_wp_name("not_a_real_family")


def test_wp_reference_sequences_covers_the_whole_live_pool(wp_refs, wp_seqs):
    assert len(wp_seqs) == len(wp_refs)
    assert set(wp_seqs) == {r.id for r in wp_refs}


def test_sequence_lengths_match_the_recorded_reference_length(wp_refs, wp_seqs):
    for ref in wp_refs:
        assert len(wp_seqs[ref.id]) == ref.length


def test_circular_reference_is_always_unresolved_with_no_terminal_evidence(wp_refs, wp_seqs):
    """CP124097.1: NE_5261's own cp26 -- circular by name, so no FASTA-only
    completeness claim is made regardless of sequence content."""
    results = assess_reference_completeness(wp_refs, wp_seqs, analysis_run_id="run1")
    cp26 = results["CP124097.1"]
    assert cp26["topology"] == "circular"
    assert cp26["level"] == "unresolved"
    assert cp26["terminal_evidence"] == []


def test_linear_reference_with_both_ends_resolved_is_supported_complete(wp_refs, wp_seqs):
    """CP124099.1: NE_5261's own lp54 -- checked directly before writing
    this test: both ends resolve cleanly."""
    results = assess_reference_completeness(wp_refs, wp_seqs, analysis_run_id="run1")
    lp54 = results["CP124099.1"]
    assert lp54["topology"] == "linear"
    assert lp54["level"] == "supported_complete"
    assert len(lp54["terminal_evidence"]) == 2
    assert all(e.method == "terminal" for e in lp54["terminal_evidence"])
    for e in lp54["terminal_evidence"]:
        assert type(e).from_json(e.to_json()) == e


def test_linear_chromosome_also_gets_a_real_terminal_assessment(wp_refs, wp_seqs):
    """Borrelia's own chromosome is linear -- it should be assessed exactly
    like a named linear plasmid, not skipped as a non-plasmid special case."""
    results = assess_reference_completeness(wp_refs, wp_seqs, analysis_run_id="run1")
    chrom = results["CP124100.1"]
    assert chrom["topology"] == "linear"
    assert chrom["level"] == "supported_complete"


def test_missing_sequence_is_simply_not_included():
    ref = build_wp_reference_records()[0]
    results = assess_reference_completeness([ref], {}, analysis_run_id="run1")
    assert results == {}
