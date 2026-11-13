"""Tests for partition_block synteny evidence, validated against real B31
replicons (the bundled test genome for the BLAST path, live NCBI GenBank
records for the annotation path) -- the whole point is that the canonical
order/strand/spacing check holds up against real data, not just synthetic
fixtures shaped to pass.
"""
import urllib.request
from pathlib import Path

import pytest
from Bio import SeqIO

from plasmid_caller.evidence.synteny import (
    synteny_partition_block_annotation_evidence,
    synteny_partition_block_blast_evidence,
)
from plasmid_caller.ingest.gbff import parse_gbff
from plasmid_caller.models import Feature, SequenceRecord, new_id, sequence_hash

TEST_FASTA = (Path(__file__).resolve().parents[1] / "src" / "plasmid_caller" / "test_data"
              / "GCF_000008685.2_ASM868v2_genomic.fna")


@pytest.fixture(scope="module")
def b31_contigs():
    return {r.id: str(r.seq) for r in SeqIO.parse(TEST_FASTA, "fasta")}


def _record_for(contig_id, seq):
    return SequenceRecord(id=sequence_hash(seq), length=len(seq), source="fasta",
                           assembly_id="B31", contig_id=contig_id)


def _fetch_gbff(tmp_path, accession):
    path = tmp_path / f"{accession}.gbff"
    url = (f"https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi"
           f"?db=nuccore&id={accession}&rettype=gb&retmode=text")
    try:
        urllib.request.urlretrieve(url, path)
    except Exception as exc:
        pytest.skip(f"network unavailable: {exc}")
    return path


@pytest.mark.parametrize("contig_id", ["NC_001857.2", "NC_001904.1"])
def test_blast_collinear_block_on_lp54_and_cp9(b31_contigs, contig_id):
    """lp54 and cp9 both carry an intact, canonically-ordered block."""
    seq = b31_contigs[contig_id]
    record = _record_for(contig_id, seq)

    evidence = synteny_partition_block_blast_evidence(record, seq, analysis_run_id="run1")
    assert len(evidence) == 1
    ev = evidence[0]

    assert ev.method == "synteny_partition_block_blast"
    assert ev.status == "hit", ev.metrics
    assert ev.metrics["grade"] == "collinear"
    assert ev.metrics["families_found"] == ["pf02414", "pf02890", "pf49"]
    assert ev.metrics["actual_order"] == ["pf02414", "pf02890", "pf49"]
    assert ev.metrics["strand"] == "+"
    assert type(ev).from_json(ev.to_json()) == ev


def test_blast_insufficient_when_only_one_family_present(b31_contigs):
    """lp5 only carries pf02414 among the three (see gene_content.py's own
    test of the same contig) -- one anchor can't establish order."""
    contig_id = "NC_000957.1"
    seq = b31_contigs[contig_id]
    record = _record_for(contig_id, seq)

    evidence = synteny_partition_block_blast_evidence(record, seq, analysis_run_id="run1")
    ev = evidence[0]

    assert ev.status == "untested"
    assert ev.metrics["grade"] == "insufficient"
    assert ev.metrics["families_found"] == ["pf02414"]


def test_blast_excludes_duplicated_loci_rather_than_mis_placing_them(b31_contigs):
    """lp28-1 carries a known duplicated copy of the block; pf02890 and pf49
    each have two physical copies that BLAST's interval merge collapses into
    one implausibly wide span -- this must be excluded, not silently
    averaged into a bogus position."""
    contig_id = "NC_001851.2"
    seq = b31_contigs[contig_id]
    record = _record_for(contig_id, seq)

    evidence = synteny_partition_block_blast_evidence(record, seq, analysis_run_id="run1")
    ev = evidence[0]

    assert ev.metrics["families_found"] == ["pf02414"]
    assert set(ev.metrics["excluded"]) == {"pf02890", "pf49"}
    assert ev.status == "untested"


def test_annotation_collinear_block_on_cp9(tmp_path):
    path = _fetch_gbff(tmp_path, "AE000791.1")
    sequence_record, _annotation_set, features = parse_gbff(path)[0]

    evidence = synteny_partition_block_annotation_evidence(sequence_record, features, analysis_run_id="run1")
    ev = evidence[0]

    assert ev.method == "synteny_partition_block_annotation"
    assert ev.status == "hit"
    assert ev.metrics["grade"] == "collinear"
    assert ev.metrics["actual_order"] == ["pf02414", "pf02890", "pf49"]


def test_annotation_pseudogene_still_counts_for_position(tmp_path):
    """cp26's pf02890 copy (BB_B11) is a known pseudogene (see
    test_annotation_gene_content_evidence.py) -- it's still physically in
    place, so synteny (unlike gene-content identity) should still see a
    collinear block: a dead gene hasn't moved."""
    path = _fetch_gbff(tmp_path, "AE000792.1")
    sequence_record, _annotation_set, features = parse_gbff(path)[0]

    evidence = synteny_partition_block_annotation_evidence(sequence_record, features, analysis_run_id="run1")
    ev = evidence[0]

    assert ev.status == "hit"
    assert ev.metrics["grade"] == "collinear"


def _synthetic_sequence_record():
    seq = "ACGT" * 100
    return SequenceRecord(id=sequence_hash(seq), length=len(seq), source="fasta",
                           assembly_id="asm1", contig_id="contig_1")


def test_annotation_untested_when_no_pfam_tags_at_all():
    record = _synthetic_sequence_record()
    feature = Feature(id=new_id("feat"), annotation_set_id=new_id("aset"), sequence_id=record.id,
                       feature_type="CDS", start=0, end=300, strand="+",
                       attributes={"product": "hypothetical protein"})

    evidence = synteny_partition_block_annotation_evidence(record, [feature], analysis_run_id="run1")
    ev = evidence[0]

    assert ev.status == "untested"
    assert ev.metrics["grade"] == "untested"
    assert "reason" in ev.metrics


def test_annotation_no_hit_when_pfam_tags_present_but_not_our_families():
    record = _synthetic_sequence_record()
    feature = Feature(id=new_id("feat"), annotation_set_id=new_id("aset"), sequence_id=record.id,
                       feature_type="CDS", start=0, end=300, strand="+",
                       attributes={"note": "identified by match to protein family HMM PF99999"})

    evidence = synteny_partition_block_annotation_evidence(record, [feature], analysis_run_id="run1")
    ev = evidence[0]

    assert ev.status == "no_hit"
    assert ev.metrics["grade"] == "absent"
    assert ev.metrics["families_found"] == []
