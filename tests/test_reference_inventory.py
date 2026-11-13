"""Tests for Phase 3 Part A reference inventory, validated against the real,
currently-installed WP/PF32 databases and their live curation metadata --
the whole point is that this reads the actual operational reference pool
(src/plasmid_caller/db/), not a copy of it.
"""
import pytest

from plasmid_caller.references.inventory import (
    DEFAULT_PF32_DATABASE,
    DEFAULT_WP_DATABASE,
    _plasmid_from_pf32_id,
    build_pf32_reference_records,
    build_wp_reference_records,
    flag_ambiguous_pf32_calls,
    load_reference_taxa,
    load_wp_parsing_dict,
)


def test_wp_records_cover_every_entry_in_the_live_parsing_dict():
    parsing_dict = load_wp_parsing_dict()
    records = build_wp_reference_records(parsing_dict=parsing_dict)

    assert len(records) == len(parsing_dict)
    assert {r.id for r in records} == set(parsing_dict)
    for r in records:
        assert r.source_db == "wp"
        assert type(r).from_json(r.to_json()) == r


def test_wp_known_reference_fields_match_the_live_dict():
    """CP124100.1: B31-adjacent strain NE_5261's own chromosome -- checked
    directly against the live dict before writing this test."""
    records = build_wp_reference_records()
    by_id = {r.id: r for r in records}

    ref = by_id["CP124100.1"]
    assert ref.name == "chromosome"
    assert ref.strain == "NE_5261"
    assert ref.genospecies == "burgdorferi"
    assert ref.length == 910422
    assert ref.release.startswith("wp-")


def test_wp_preserves_compound_ambiguous_calls_verbatim():
    """31 of 1161 live WP references carry a compound, unresolved PF32-style
    call ("cp32-1+5" etc.) -- these must survive into the manifest as-is,
    not be guessed at or silently dropped."""
    records = build_wp_reference_records()
    compound = [r for r in records if "+" in r.name]
    assert len(compound) == 31
    assert all(r.source_db == "wp" for r in compound)


@pytest.mark.parametrize("reference_id, expected_name", [
    ("156a_cp26_ParA_1", "cp26"),
    ("80a_chromosome_ParA_2", "chromosome"),
    ("HO14_NovelPFam32_DatabaseShortContig_ParA_X", "HO14_NovelPFam32"),
    ("PotiB2_lp32-3#2_ParA_X", "lp32-3#2"),
])
def test_plasmid_from_pf32_id_real_cases(reference_id, expected_name):
    assert _plasmid_from_pf32_id(reference_id) == expected_name


def test_pf32_records_cover_every_pf32_row_in_reference_taxa():
    reference_taxa = load_reference_taxa()
    expected_ids = {ref_id for (db, ref_id) in reference_taxa if db == "pf32"}

    records = build_pf32_reference_records(reference_taxa=reference_taxa)

    assert {r.id for r in records} == expected_ids
    for r in records:
        assert r.source_db == "pf32"
        assert r.length and r.length > 0  # real protein length from blastdbcmd
        assert type(r).from_json(r.to_json()) == r


def test_hash_sub_numbering_is_not_flagged_ambiguous_but_dash_joined_compounds_are():
    """"#"-sub-numbered labels (e.g. lp32-3#2) are a real structural
    distinction, not an unresolved multi-family call, so must never be
    flagged. "lp36-28-4" IS a real compound label in the live PF32 pool
    (ambiguous between lp36 and lp28-4, written with dashes instead of
    "+") -- caught by the Phase 6 benchmark as a gap in an earlier,
    "+"-only version of this check."""
    records = build_pf32_reference_records()
    flagged_names = {r.name for r in flag_ambiguous_pf32_calls(records)}
    assert "lp32-3#2" not in flagged_names
    assert flagged_names == {"lp36-28-4"}


def test_default_release_derived_from_the_live_blast_db_metadata():
    records = build_wp_reference_records()
    assert all(r.release == records[0].release for r in records)
    assert DEFAULT_WP_DATABASE.with_suffix(".njs").is_file()


def test_default_release_present_for_pf32_too():
    assert DEFAULT_PF32_DATABASE.with_suffix(".pjs").is_file()
    records = build_pf32_reference_records()
    assert all(r.release == records[0].release for r in records)
