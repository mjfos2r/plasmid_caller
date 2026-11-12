from plasmid_caller.evidence import circularization_evidence
from plasmid_caller.models import SequenceRecord, sequence_hash


def test_circularization_evidence_is_an_honest_placeholder():
    seq = "ACGT" * 50
    record = SequenceRecord(id=sequence_hash(seq), length=len(seq), source="fasta",
                             assembly_id="asm1", contig_id="contig_1")
    evidence = circularization_evidence(record, seq, analysis_run_id="run1")

    assert len(evidence) == 1
    ev = evidence[0]
    assert ev.method == "circularization"
    assert ev.status == "untested"
    assert "reason" in ev.metrics
    assert ev.sequence_id == record.id
    assert ev.assembly_id == "asm1" and ev.contig_id == "contig_1"
    assert type(ev).from_json(ev.to_json()) == ev


def test_circularization_evidence_accepts_future_graph_reads_hooks_as_no_ops():
    seq = "ACGT" * 50
    record = SequenceRecord(id=sequence_hash(seq), length=len(seq), source="fasta",
                             assembly_id="asm1", contig_id="contig_1")
    with_hooks = circularization_evidence(record, seq, analysis_run_id="run1",
                                           reads="some/reads.fastq", assembly_graph="some/graph.gfa")
    assert with_hooks[0].status == "untested"
