"""Tests for the Phase 5 resolver: parse_family_name unit tests, hand-built
EvidenceRecord scenarios for branches the real bundled genome doesn't
happen to exercise (disagreement, chromosome override, unclassified,
rearrangement), and a real-data comparison against the legacy adapter's own
decide_call() output -- the acceptance criterion from the development plan
is that the new resolver reports differences and explains them, not that it
reproduces legacy output byte-for-byte.
"""
import logging
import sys
from pathlib import Path

import pandas as pd
import pytest

from plasmid_caller import main as pc
from plasmid_caller.evidence import adapt_contig
from plasmid_caller.models import EvidenceRecord, SequenceRecord, new_id, sequence_hash
from plasmid_caller.resolver import parse_family_name, resolve_classification
from plasmid_caller.resolver.resolver import RESOLVER_VERSION

TEST_DATA = Path(__file__).resolve().parents[1] / "src" / "plasmid_caller" / "test_data"
TEST_FASTA = TEST_DATA / "GCF_000008685.2_ASM868v2_genomic.fna"


@pytest.mark.parametrize("name, expected", [
    ("lp28-1", ("lp28", "lp28-1")),
    ("lp28-14", ("lp28", "lp28-14")),
    ("cp32-9", ("cp32", "cp32-9")),
    ("lp54", ("lp54", None)),       # singleton family, no subfamily split
    ("cp26", ("cp26", None)),
    ("chromosome", ("chromosome", None)),
    ("Chromosome", ("chromosome", None)),
    ("cp32-1+5", (None, None)),     # compound ambiguous call -- not parsed
    ("lp32-3#2", ("lp32", "lp32-3#2")),  # real structural sub-numbering, not ambiguity
    (None, (None, None)),
    ("", (None, None)),
])
def test_parse_family_name(name, expected):
    assert parse_family_name(name) == expected


def _seq_record(length=30000, topology_claim=None):
    seq = "ACGT" * (length // 4)
    return SequenceRecord(id=sequence_hash(seq), length=length, source="fasta",
                           assembly_id="asm1", contig_id="contig_1", topology_claim=topology_claim)


def _ev(method, status, metrics=None, target_reference_id=None):
    return EvidenceRecord(id=new_id("ev"), analysis_run_id="run1", sequence_id="s", assembly_id="a",
                           contig_id="c", method=method, status=status, metrics=metrics or {},
                           target_reference_id=target_reference_id)


def test_disagreement_between_pf32_and_wp_is_flagged_ambiguous_not_silently_resolved():
    pf32 = _ev("pf32", "hit", {"plasmid_name": "cp32-1"})
    wp = _ev("wp", "hit", {"plasmid_name": "cp32-3"})
    cls = resolve_classification([pf32, wp], analysis_run_id="run1", sequence_record=_seq_record())

    assert cls.major_family == "cp32"  # PF32 preferred, per established priority
    assert cls.subfamily == "cp32-1"
    assert cls.uncertainty == "ambiguous"
    assert cls.supporting_evidence_ids == [pf32.id]
    assert cls.contradicting_evidence_ids == [wp.id]
    assert "disagree" in cls.decision_rule


def test_pf32_and_wp_agreement_is_not_flagged():
    pf32 = _ev("pf32", "hit", {"plasmid_name": "lp54"})
    wp = _ev("wp", "hit", {"plasmid_name": "lp54"})
    cls = resolve_classification([pf32, wp], analysis_run_id="run1", sequence_record=_seq_record())

    assert cls.major_family == "lp54"
    assert cls.uncertainty is None
    assert set(cls.supporting_evidence_ids) == {pf32.id, wp.id}
    assert cls.contradicting_evidence_ids == []


def test_neither_method_hitting_is_unclassified():
    pf32 = _ev("pf32", "below_threshold", {"plasmid_name": "lp54"})
    wp = _ev("wp", "no_hit", {"plasmid_name": None})
    cls = resolve_classification([pf32, wp], analysis_run_id="run1", sequence_record=_seq_record())

    assert cls.major_family is None
    assert cls.uncertainty == "unclassified"
    assert set(cls.contradicting_evidence_ids) == {pf32.id, wp.id}


def test_multiple_pf32_loci_sets_structural_variant_fusion():
    pf32 = _ev("pf32", "hit", {"plasmid_name": "lp56", "multiple_loci": True, "concat_call": "lp56:::cp32-10"})
    cls = resolve_classification([pf32], analysis_run_id="run1", sequence_record=_seq_record())

    assert cls.structural_variant == "fusion"
    assert cls.major_family == "lp56:::cp32-10"  # unparseable concat string preserved verbatim
    assert cls.uncertainty is None
    assert cls.supporting_evidence_ids == [pf32.id]


def test_multiple_pf32_loci_naming_the_same_family_is_not_a_fusion():
    """scoring.py's own _concat_pf32 appends a trailing "*" (not ":::")
    when every PF32 locus named the SAME family -- real case caught by the
    Phase 6 benchmark: a bavariensis lp25 contig had two PF32 loci, both
    "lp25", giving concat_call="lp25*". An earlier version of this resolver
    treated that as a fusion and returned the literal string "lp25*" as
    major_family instead of resolving the real, agreed-on family."""
    pf32 = _ev("pf32", "hit", {"plasmid_name": "lp25", "multiple_loci": True, "concat_call": "lp25*"})
    wp = _ev("wp", "hit", {"plasmid_name": "lp25"})
    cls = resolve_classification([pf32, wp], analysis_run_id="run1", sequence_record=_seq_record())

    assert cls.major_family == "lp25"
    assert cls.subfamily is None
    assert cls.structural_variant is None
    assert cls.uncertainty is None


def test_chromosome_override_for_large_contigs_mirrors_legacy():
    pf32 = _ev("pf32", "below_threshold", {"plasmid_name": "lp28-1"})  # a spurious small-gene hit
    wp = _ev("wp", "hit", {"plasmid_name": "chromosome"})
    cls = resolve_classification([pf32, wp], analysis_run_id="run1",
                                  sequence_record=_seq_record(length=900_000))

    assert cls.major_family == "chromosome"
    assert cls.subfamily is None
    assert cls.supporting_evidence_ids == [wp.id]


def test_large_contig_with_no_chromosome_hit_falls_back_to_wp():
    pf32 = _ev("pf32", "hit", {"plasmid_name": "lp54"})
    wp = _ev("wp", "hit", {"plasmid_name": "lp54"})
    cls = resolve_classification([pf32, wp], analysis_run_id="run1",
                                  sequence_record=_seq_record(length=900_000))

    assert cls.major_family == "lp54"


def test_synteny_rearranged_sets_structural_variant_when_not_already_fusion():
    pf32 = _ev("pf32", "hit", {"plasmid_name": "lp28-1"})
    wp = _ev("wp", "hit", {"plasmid_name": "lp28-1"})
    synteny = _ev("synteny_partition_block_blast", "below_threshold", {"grade": "rearranged"})
    cls = resolve_classification([pf32, wp, synteny], analysis_run_id="run1", sequence_record=_seq_record())

    assert cls.structural_variant == "rearrangement"
    assert synteny.id in cls.supporting_evidence_ids


def test_fusion_takes_priority_over_a_separate_rearrangement_signal():
    pf32 = _ev("pf32", "hit", {"plasmid_name": "lp56", "multiple_loci": True, "concat_call": "lp56:::cp32-10"})
    synteny = _ev("synteny_partition_block_blast", "below_threshold", {"grade": "rearranged"})
    cls = resolve_classification([pf32, synteny], analysis_run_id="run1", sequence_record=_seq_record())

    assert cls.structural_variant == "fusion"  # the more specific/certain signal wins


def test_collinear_synteny_is_recorded_as_supporting():
    pf32 = _ev("pf32", "hit", {"plasmid_name": "cp9"})
    wp = _ev("wp", "hit", {"plasmid_name": "cp9"})
    synteny = _ev("synteny_partition_block_annotation", "hit", {"grade": "collinear"})
    cls = resolve_classification([pf32, wp, synteny], analysis_run_id="run1", sequence_record=_seq_record())

    assert cls.structural_variant is None
    assert synteny.id in cls.supporting_evidence_ids


def test_every_resolved_classification_round_trips():
    pf32 = _ev("pf32", "hit", {"plasmid_name": "lp54"})
    cls = resolve_classification([pf32], analysis_run_id="run1", sequence_record=_seq_record())
    assert cls.resolver_version == RESOLVER_VERSION
    assert type(cls).from_json(cls.to_json()) == cls


@pytest.fixture(scope="module")
def baseline_summary(tmp_path_factory):
    """Real CLI run against the bundled genome -- same fixture pattern as
    test_legacy_adapter.py, including the logger save/restore."""
    output_dir = tmp_path_factory.mktemp("resolver_comparison")
    argv = ["plasmid_caller", "-i", str(TEST_FASTA), "-o", str(output_dir), "-t", "2", "--quiet"]
    logger = logging.getLogger("plasmid_caller")
    saved_handlers, saved_propagate, saved_level = list(logger.handlers), logger.propagate, logger.level
    old_argv = sys.argv
    sys.argv = argv
    try:
        assert pc.main() == 0
    finally:
        sys.argv = old_argv
        logger.handlers = saved_handlers
        logger.propagate = saved_propagate
        logger.level = saved_level
    return pd.read_csv(output_dir / "summary_all_calls.tsv", sep="\t")


def test_real_data_agreement_splits_major_family_and_subfamily_cleanly(baseline_summary):
    """Every one of the bundled genome's established subfamily calls
    (lp28-N, cp32-N) must split cleanly into major_family + subfamily,
    agreeing with the legacy single-string call, not diverging from it."""
    run_id = new_id("run")
    checked_a_subfamily_case = False
    for _, row in baseline_summary.iterrows():
        sequence_record, evidence, legacy_cls = adapt_contig(row, analysis_run_id=run_id)
        new_cls = resolve_classification(evidence, analysis_run_id=run_id, sequence_record=sequence_record)

        if legacy_cls.uncertainty == "unclassified":
            assert new_cls.major_family is None
            continue
        if ":::" in str(legacy_cls.major_family):
            assert new_cls.structural_variant == "fusion"
            continue
        major, sub = parse_family_name(legacy_cls.major_family)
        if sub is not None:
            checked_a_subfamily_case = True
        assert new_cls.major_family == (major or legacy_cls.major_family)
        if sub is not None:
            assert new_cls.subfamily == sub
    assert checked_a_subfamily_case  # the real genome must actually exercise lp28-N/cp32-N calls


def test_real_data_known_fusion_contig_gets_flagged(baseline_summary):
    """NC_000956.1 (lp56) is known, from this exact bundled genome, to carry
    a second PF32 locus -- confirmed directly before writing this test."""
    run_id = new_id("run")
    row = baseline_summary[baseline_summary["contig_id"] == "NC_000956.1"].iloc[0]
    sequence_record, evidence, _legacy_cls = adapt_contig(row, analysis_run_id=run_id)
    new_cls = resolve_classification(evidence, analysis_run_id=run_id, sequence_record=sequence_record)

    assert new_cls.structural_variant == "fusion"
    assert new_cls.uncertainty is None
