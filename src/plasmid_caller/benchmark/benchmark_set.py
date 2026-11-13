"""Phase 6 benchmark set: one held-out strain per genospecies, the one with
the most recorded replicons in that genospecies group -- directly serves
the plan's "cross-genospecies sequences, especially underrepresented taxa"
requirement by guaranteeing every genospecies currently in the WP pool gets
a held-out test case, not just the three (bavariensis, afzelii, mayonii)
exercised ad hoc during Phase 3's curation testing -- all three are still
included here, now alongside the other 19.

A held-out strain's accessions are removed from BOTH the WP and PF32
reference pools before classifying its own replicons -- Phase 3's own
held-out testing only excluded WP, which left a real (if minor) leakage
gap on the PF32 side that this closes.

This is a live selection, not a frozen list: it always reflects whatever
reference pool is actually installed. Reproducibility depends on the pool
version (see references/inventory.py's own release-tag handling for the
same tradeoff) -- rerunning against a changed pool may pick different
strains, which is itself useful signal (a benchmark strain disappearing or
changing composition is worth noticing), not something to paper over with
a stale snapshot.
"""
import collections

from ..references.inventory import load_reference_taxa, load_wp_parsing_dict


def select_benchmark_strains(parsing_dict=None) -> dict:
    """{genospecies: strain} -- the best-represented strain (most recorded
    WP replicons) for every genospecies currently in the WP pool."""
    parsing_dict = load_wp_parsing_dict() if parsing_dict is None else parsing_dict
    by_strain = collections.defaultdict(list)
    for acc, info in parsing_dict.items():
        by_strain[(info["genospecies"], info["strain"])].append(acc)

    chosen = {}
    for (genospecies, strain), accessions in by_strain.items():
        if genospecies not in chosen or len(accessions) > len(chosen[genospecies][1]):
            chosen[genospecies] = (strain, accessions)
    return {genospecies: strain for genospecies, (strain, _accessions) in chosen.items()}


def held_out_accessions(benchmark_strains: dict, *, wp_parsing_dict=None, reference_taxa=None) -> tuple[set, set]:
    """(wp_accessions, pf32_reference_ids) -- every reference, in EITHER
    pool, belonging to any of `benchmark_strains` ({genospecies: strain}).
    Exclude these from both pools before classifying the benchmark's own
    replicons, so no benchmark case (or another benchmark case) can be
    "helped" by its own reference still being in the pool.
    """
    wp_parsing_dict = load_wp_parsing_dict() if wp_parsing_dict is None else wp_parsing_dict
    reference_taxa = load_reference_taxa() if reference_taxa is None else reference_taxa
    strain_pairs = set(benchmark_strains.items())

    wp_ids = {acc for acc, info in wp_parsing_dict.items()
              if (info["genospecies"], info["strain"]) in strain_pairs}
    pf32_ids = {ref_id for (database, ref_id), row in reference_taxa.items()
                if database == "pf32" and (row["genospecies"], row["strain"]) in strain_pairs}
    return wp_ids, pf32_ids
