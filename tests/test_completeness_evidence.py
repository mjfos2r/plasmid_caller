"""Tests for completeness evidence: a pure consumer of topology_claim plus
already-computed terminal EvidenceRecords, not the raw sequence -- so these
build terminal records directly (synthetic and real-telomere-backed, as
test_terminal_evidence.py does) rather than re-running BLAST or ingestion.
"""
import random

import pytest

from plasmid_caller.evidence.completeness import completeness_evidence
from plasmid_caller.evidence.terminal import reverse_complement, terminal_evidence
from plasmid_caller.models import EvidenceRecord, SequenceRecord, new_id, sequence_hash

LP56_L = "AATTTATTATCTTTTAGTATAATGCACTAAAA"  # real telomere, FJ472325 (see test_terminal_evidence.py)


def _record(topology_claim=None):
    seq = "ACGT" * 50
    return SequenceRecord(id=sequence_hash(seq), length=len(seq), source="fasta",
                           assembly_id="asm1", contig_id="contig_1", topology_claim=topology_claim)


def _terminal_record(end, grade):
    return EvidenceRecord(id=new_id("ev"), analysis_run_id="run1", sequence_id="x",
                           assembly_id="a", contig_id="c", method="terminal",
                           status={"resolved": "hit", "internal": "below_threshold",
                                   "truncated": "untested", "absent": "no_hit"}[grade],
                           metrics={"end": end, "grade": grade})


@pytest.mark.parametrize("topology_claim", ["circular"])
def test_circular_claim_is_complete_regardless_of_termini(topology_claim):
    ev = completeness_evidence(_record(topology_claim), [], analysis_run_id="run1")[0]
    assert ev.status == "hit"
    assert ev.metrics["grade"] == "complete"
    assert ev.metrics["basis"] == "topology_claim"


def test_linear_claim_both_resolved_is_complete():
    terminal = [_terminal_record("5p", "resolved"), _terminal_record("3p", "resolved")]
    ev = completeness_evidence(_record("linear"), terminal, analysis_run_id="run1")[0]
    assert ev.status == "hit"
    assert ev.metrics["grade"] == "complete"


@pytest.mark.parametrize("bad_grade", ["internal", "absent"])
def test_linear_claim_with_a_bad_terminus_is_incomplete(bad_grade):
    terminal = [_terminal_record("5p", "resolved"), _terminal_record("3p", bad_grade)]
    ev = completeness_evidence(_record("linear"), terminal, analysis_run_id="run1")[0]
    assert ev.status == "below_threshold"
    assert ev.metrics["grade"] == "incomplete"


def test_linear_claim_with_only_a_short_truncated_end_is_untested_not_incomplete():
    terminal = [_terminal_record("5p", "resolved"), _terminal_record("3p", "truncated")]
    ev = completeness_evidence(_record("linear"), terminal, analysis_run_id="run1")[0]
    assert ev.status == "untested"
    assert ev.metrics["grade"] == "untested"


def test_no_topology_claim_both_resolved_infers_complete_linear():
    terminal = [_terminal_record("5p", "resolved"), _terminal_record("3p", "resolved")]
    ev = completeness_evidence(_record(None), terminal, analysis_run_id="run1")[0]
    assert ev.status == "hit"
    assert ev.metrics["grade"] == "complete"
    assert ev.metrics["topology_inferred"] == "linear"


def test_no_topology_claim_with_absent_terminus_is_untested_not_incomplete():
    """An 'absent' telomere with no declared topology is equally consistent
    with a genuinely circular molecule (no termini expected at all) -- must
    not be read as a truncation defect without knowing the expected topology."""
    terminal = [_terminal_record("5p", "resolved"), _terminal_record("3p", "absent")]
    ev = completeness_evidence(_record(None), terminal, analysis_run_id="run1")[0]
    assert ev.status == "untested"
    assert ev.metrics["grade"] == "untested"
    assert "circular" in ev.metrics["reason"]


def test_missing_terminal_records_entirely_is_untested():
    ev = completeness_evidence(_record("linear"), [], analysis_run_id="run1")[0]
    assert ev.status == "untested"
    assert ev.metrics["terminal_grades"] == {}


def test_integration_with_real_terminal_evidence_output():
    """Glue test: feed completeness_evidence terminal.py's own real output,
    not hand-built records, for one synthetic-but-real-telomere contig."""
    seq = "".join(random.Random(11).choices("ACGT", k=200)) + reverse_complement(LP56_L)
    record = SequenceRecord(id=sequence_hash(seq), length=len(seq), source="fasta",
                             assembly_id="asm1", contig_id="contig_1", topology_claim="linear")
    terminal = terminal_evidence(record, seq, analysis_run_id="run1")

    ev = completeness_evidence(record, terminal, analysis_run_id="run1")[0]
    assert ev.status == "below_threshold"  # real 5p end is absent in this construction
    assert ev.metrics["grade"] == "incomplete"
    assert type(ev).from_json(ev.to_json()) == ev
