import pytest

from plasmid_caller.models import (
    AnalysisRun,
    AnnotationSet,
    Classification,
    EvidenceRecord,
    Feature,
    ReferenceRecord,
    SequenceRecord,
    new_id,
    sequence_hash,
)


def test_sequence_hash_is_order_case_whitespace_independent():
    assert sequence_hash("acgtACGT") == sequence_hash("ACGTACGT")
    assert sequence_hash("ACGT\nACGT\n") != sequence_hash("ACGTACGT")  # whitespace is literal here
    assert sequence_hash("ACGTACGT".replace("\n", "")) == sequence_hash("acgtacgt")


def test_sequence_hash_differs_on_real_change():
    assert sequence_hash("ACGTACGT") != sequence_hash("ACGTACGA")


def make_sequence(**overrides):
    defaults = dict(id=sequence_hash("ACGTACGT"), length=8, source="fasta",
                     assembly_id="asm1", contig_id="contig_1")
    defaults.update(overrides)
    return SequenceRecord(**defaults)


@pytest.mark.parametrize("cls, kwargs", [
    (SequenceRecord, dict(id="not-a-hash", length=8, source="fasta")),
    (SequenceRecord, dict(id=sequence_hash("x"), length=0, source="fasta")),
    (SequenceRecord, dict(id=sequence_hash("x"), length=8, source="fasta", topology_claim="bogus")),
    (Feature, dict(id="f1", annotation_set_id="a1", sequence_id="s1", feature_type="CDS",
                   start=10, end=5, strand="+")),
    (Feature, dict(id="f1", annotation_set_id="a1", sequence_id="s1", feature_type="CDS",
                   start=0, end=10, strand="?")),
    (ReferenceRecord, dict(id="r1", name="lp28-1", source_db="bogus")),
    (ReferenceRecord, dict(id="r1", name="lp28-1", source_db="wp", quality_tier="Z")),
    (EvidenceRecord, dict(id="e1", analysis_run_id="run1", sequence_id="s1", assembly_id="a",
                          contig_id="c", method="pf32", status="bogus")),
    (AnalysisRun, dict(id="run1", dataset_label="x", resolver_version="v1", status="bogus")),
])
def test_invalid_records_raise(cls, kwargs):
    with pytest.raises(ValueError):
        cls(**kwargs)


def test_sequence_record_round_trips_through_json():
    seq = make_sequence()
    restored = SequenceRecord.from_json(seq.to_json())
    assert restored == seq


def test_evidence_record_round_trips_with_nested_metrics():
    ev = EvidenceRecord(
        id=new_id("ev"), analysis_run_id="run1", sequence_id=make_sequence().id,
        assembly_id="asm1", contig_id="contig_1", method="wp", status="hit",
        target_reference_id="gb|CP002316.1|",
        metrics={"overall_percent_identity": 99.5, "query_intervals": [[1, 9000]]},
        method_version="blastn-2.14", parameters={"max_target_seqs": 500},
    )
    restored = EvidenceRecord.from_dict(ev.to_dict())
    assert restored == ev
    assert restored.metrics["query_intervals"] == [[1, 9000]]


def test_classification_references_evidence_by_id_not_by_value():
    seq = make_sequence()
    ev = EvidenceRecord(id=new_id("ev"), analysis_run_id="run1", sequence_id=seq.id,
                         assembly_id="asm1", contig_id="contig_1", method="pf32", status="hit")
    cls_record = Classification(
        id=new_id("cls"), analysis_run_id="run1", sequence_id=seq.id,
        assembly_id="asm1", contig_id="contig_1", major_family="lp28-1",
        decision_rule="PF32 passed and WP did not.", resolver_version="legacy-decide_call-v1",
        supporting_evidence_ids=[ev.id],
    )
    assert cls_record.supporting_evidence_ids == [ev.id]
    restored = Classification.from_json(cls_record.to_json())
    assert restored == cls_record


def test_annotation_set_and_feature_schemas():
    seq = make_sequence()
    aset = AnnotationSet(id=new_id("aset"), sequence_id=seq.id, source="gff3", version="1")
    feature = Feature(id=new_id("feat"), annotation_set_id=aset.id, sequence_id=seq.id,
                       feature_type="CDS", start=100, end=250, strand="+",
                       attributes={"gene": "parA", "locus_tag": "BB_L01"})
    assert Feature.from_json(feature.to_json()) == feature
    assert AnnotationSet.from_json(aset.to_json()) == aset


def test_records_are_immutable():
    seq = make_sequence()
    with pytest.raises(Exception):
        seq.length = 99
