"""Tests for the Phase 6 benchmark set selection and held-out splitting --
the cheap, structural parts (no BLAST rebuild, no real pipeline run; that's
runner.main(), deliberately excluded from the regular test suite -- see its
own module docstring).
"""
from plasmid_caller.benchmark.benchmark_set import held_out_accessions, select_benchmark_strains
from plasmid_caller.references.inventory import load_wp_parsing_dict


def test_select_benchmark_strains_covers_every_genospecies_in_the_pool():
    parsing_dict = load_wp_parsing_dict()
    all_genospecies = {info["genospecies"] for info in parsing_dict.values()}

    strains = select_benchmark_strains(parsing_dict)

    assert set(strains) == all_genospecies


def test_selected_strain_is_the_most_represented_one_in_its_genospecies():
    parsing_dict = load_wp_parsing_dict()
    strains = select_benchmark_strains(parsing_dict)

    for genospecies, chosen_strain in strains.items():
        members = [info for info in parsing_dict.values() if info["genospecies"] == genospecies]
        chosen_count = sum(1 for info in members if info["strain"] == chosen_strain)
        for other_strain in {info["strain"] for info in members}:
            other_count = sum(1 for info in members if info["strain"] == other_strain)
            assert chosen_count >= other_count


def test_held_out_accessions_cover_exactly_the_chosen_strains_wp_side():
    parsing_dict = load_wp_parsing_dict()
    strains = select_benchmark_strains(parsing_dict)

    wp_ids, _pf32_ids = held_out_accessions(strains, wp_parsing_dict=parsing_dict)

    expected_wp = {acc for acc, info in parsing_dict.items()
                   if (info["genospecies"], info["strain"]) in set(strains.items())}
    assert wp_ids == expected_wp
    assert len(wp_ids) >= len(strains)  # every chosen strain contributes at least one WP reference


def test_held_out_accessions_matches_pf32_by_id_prefix_not_the_empty_strain_column():
    """PF32's own `strain` column is empty for every reference in the live
    pool (checked directly) -- matching on it, as an earlier version of
    held_out_accessions did, excludes nothing, ever. A real, previously
    latent gap: it happened not to matter for Phase 6 round 1 because none
    of its 22 benchmark strains had any PF32 entry yet. Adding
    lp32-5/lp32-10 PF32 sequences for 4 of them (see
    notes/pf32_lp32_additions.md) made it matter -- this is the concrete
    regression check for the fix."""
    parsing_dict = load_wp_parsing_dict()
    strains = select_benchmark_strains(parsing_dict)
    assert strains["afzelii"] == "PKo"
    assert strains["californiensis"] == "CA443"
    assert strains["garinii"] == "PBes"
    assert strains["japonica"] == "HO14"

    _wp_ids, pf32_ids = held_out_accessions(strains)

    assert "PKo_lp32-10_ParA_AEL70559.1" in pf32_ids
    assert "CA443_lp32-5_ParA_XPC91284.1" in pf32_ids
    assert "PBes_lp32-10_ParA_WZL54786.1" in pf32_ids
    assert "HO14_lp32-5_ParA_XPC97994.1" in pf32_ids
    # PKo's own other (pre-existing) PF32 entries must be held out too, not just the new one
    assert "PKo_cp32-5_ParA_AEL70284.1" in pf32_ids


def test_held_out_accessions_empty_for_no_strains():
    wp_ids, pf32_ids = held_out_accessions({})
    assert wp_ids == set()
    assert pf32_ids == set()
