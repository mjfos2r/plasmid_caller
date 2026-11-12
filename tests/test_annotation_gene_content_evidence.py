"""Tests for annotation-based gene-content evidence, validated against real
GenBank data (not just synthetic fixtures) since the whole point is reading
an already-annotated genome's own Feature records correctly.
"""
import urllib.request

import pytest

from plasmid_caller.evidence.gene_content import annotation_gene_content_evidence
from plasmid_caller.ingest.gbff import parse_gbff
from plasmid_caller.models import Feature, SequenceRecord, new_id, sequence_hash


def _fetch_gbff(tmp_path, accession):
    path = tmp_path / f"{accession}.gbff"
    url = (f"https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi"
           f"?db=nuccore&id={accession}&rettype=gb&retmode=text")
    try:
        urllib.request.urlretrieve(url, path)
    except Exception as exc:
        pytest.skip(f"network unavailable: {exc}")
    return path


def test_cp9_annotation_finds_all_three_families_as_hit(tmp_path):
    """cp9 (AE000791.1) carries one intact copy each of pf02414/pf02890/pf49
    (loci BB_C01/C02/C03) -- already confirmed in this session's own research."""
    path = _fetch_gbff(tmp_path, "AE000791.1")
    sequence_record, _annotation_set, features = parse_gbff(path)[0]

    evidence = annotation_gene_content_evidence(sequence_record, features, analysis_run_id="run1")
    by_family = {e.metrics["family"]: e for e in evidence}

    assert by_family["pf02414"].status == "hit"
    assert by_family["pf02414"].metrics["locus_tag"] == "BB_C01"
    assert by_family["pf02890"].status == "hit"
    assert by_family["pf02890"].metrics["locus_tag"] == "BB_C02"
    assert by_family["pf49"].status == "hit"
    assert by_family["pf49"].metrics["locus_tag"] == "BB_C03"
    for e in evidence:
        assert e.method == "gene_content_annotation"
        assert type(e).from_json(e.to_json()) == e


def test_cp26_annotation_flags_a_known_pseudogene(tmp_path):
    """cp26's own pf02890 copy (BB_B11) is a known pseudogene -- confirmed
    directly in pseudogenes.json from the partition_block build."""
    path = _fetch_gbff(tmp_path, "AE000792.1")
    sequence_record, _annotation_set, features = parse_gbff(path)[0]

    evidence = annotation_gene_content_evidence(sequence_record, features, analysis_run_id="run1")
    by_family = {e.metrics["family"]: e for e in evidence}

    assert by_family["pf02890"].status == "below_threshold"
    assert by_family["pf02890"].metrics["pseudo"] is True
    assert by_family["pf02890"].metrics["locus_tag"] == "BB_B11"
    # pf02414 (BB_B10) and pf49 (BB_B13) are intact on cp26.
    assert by_family["pf02414"].status == "hit"
    assert by_family["pf49"].status == "hit"


def _synthetic_sequence_record():
    seq = "ACGT" * 100
    return SequenceRecord(id=sequence_hash(seq), length=len(seq), source="fasta",
                           assembly_id="asm1", contig_id="contig_1")


def test_untested_when_annotation_has_no_pfam_tags_at_all():
    """A genome annotated by a different pipeline with no Pfam hits recorded
    is a real "we can't check this", not "the gene is absent"."""
    record = _synthetic_sequence_record()
    feature = Feature(id=new_id("feat"), annotation_set_id=new_id("aset"), sequence_id=record.id,
                       feature_type="CDS", start=0, end=300, strand="+",
                       attributes={"product": "hypothetical protein"})

    evidence = annotation_gene_content_evidence(record, [feature], analysis_run_id="run1")
    for e in evidence:
        assert e.status == "untested"
        assert "reason" in e.metrics


def test_no_hit_when_annotation_has_pfam_tags_but_not_for_this_family():
    """Pfam-tagged annotation IS present, just none of the three families --
    a real, checked absence, distinct from the untested case above."""
    record = _synthetic_sequence_record()
    feature = Feature(id=new_id("feat"), annotation_set_id=new_id("aset"), sequence_id=record.id,
                       feature_type="CDS", start=0, end=300, strand="+",
                       attributes={"note": "identified by match to protein family HMM PF99999"})

    evidence = annotation_gene_content_evidence(record, [feature], analysis_run_id="run1")
    for e in evidence:
        assert e.status == "no_hit"
        assert "reason" not in e.metrics
