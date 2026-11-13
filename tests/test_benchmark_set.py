"""Tests for the Phase 6 benchmark set selection and held-out splitting --
the cheap, structural parts (no BLAST rebuild, no real pipeline run; that's
runner.main(), deliberately excluded from the regular test suite -- see its
own module docstring).
"""
from plasmid_caller.benchmark.benchmark_set import held_out_accessions, select_benchmark_strains
from plasmid_caller.references.inventory import load_reference_taxa, load_wp_parsing_dict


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


def test_held_out_accessions_cover_exactly_the_chosen_strains():
    parsing_dict = load_wp_parsing_dict()
    reference_taxa = load_reference_taxa()
    strains = select_benchmark_strains(parsing_dict)

    wp_ids, pf32_ids = held_out_accessions(strains, wp_parsing_dict=parsing_dict, reference_taxa=reference_taxa)

    expected_wp = {acc for acc, info in parsing_dict.items()
                   if (info["genospecies"], info["strain"]) in set(strains.items())}
    expected_pf32 = {ref_id for (database, ref_id), row in reference_taxa.items()
                      if database == "pf32" and (row["genospecies"], row["strain"]) in set(strains.items())}

    assert wp_ids == expected_wp
    assert pf32_ids == expected_pf32
    assert len(wp_ids) >= len(strains)  # every chosen strain contributes at least one WP reference


def test_held_out_accessions_empty_for_no_strains():
    wp_ids, pf32_ids = held_out_accessions({})
    assert wp_ids == set()
    assert pf32_ids == set()
