import pytest

from plasmid_caller.ingest.gff3 import SequenceReconciliationError, parse_gff3
from plasmid_caller.models import sequence_hash

GFF3_TEXT = """\
##gff-version 3
##sequence-region contig_1 1 500
contig_1\t.\tgene\t1\t300\t.\t+\t.\tID=gene1;Name=fakeA
contig_1\t.\tCDS\t10\t290\t.\t+\t0\tID=cds1;Parent=gene1;product=fake test protein
contig_2\t.\tgene\t50\t100\t.\t-\t.\tID=gene2;Name=fakeB
"""

SEQUENCES = {
    "contig_1": "A" * 500,
    "contig_2": "C" * 200,
}


def test_parse_gff3_builds_sequence_records_only_for_referenced_seqids(tmp_path):
    gff_path = tmp_path / "test.gff3"
    gff_path.write_text(GFF3_TEXT)

    results = parse_gff3(gff_path, SEQUENCES, assembly_id="asmY")
    by_contig = {sr.contig_id: (sr, aset, feats) for sr, aset, feats in results}

    assert set(by_contig) == {"contig_1", "contig_2"}
    sr1, aset1, feats1 = by_contig["contig_1"]
    assert sr1.id == sequence_hash(SEQUENCES["contig_1"])
    assert sr1.length == 500
    assert sr1.source == "gff3"
    assert sr1.assembly_id == "asmY"
    assert aset1.source == "gff3"


def test_parse_gff3_converts_1based_inclusive_to_0based_half_open(tmp_path):
    gff_path = tmp_path / "test.gff3"
    gff_path.write_text(GFF3_TEXT)
    results = parse_gff3(gff_path, SEQUENCES)
    _, _, feats1 = next(r for r in results if r[0].contig_id == "contig_1")

    gene = next(f for f in feats1 if f.feature_type == "gene")
    cds = next(f for f in feats1 if f.feature_type == "CDS")
    # GFF3 "1 300" (1-based inclusive, 300 bases) -> 0-based half-open [0, 300)
    assert (gene.start, gene.end) == (0, 300)
    # GFF3 "10 290" (1-based inclusive) -> [9, 290)
    assert (cds.start, cds.end) == (9, 290)


def test_parse_gff3_resolves_parent_child_relationship(tmp_path):
    gff_path = tmp_path / "test.gff3"
    gff_path.write_text(GFF3_TEXT)
    results = parse_gff3(gff_path, SEQUENCES)
    _, _, feats1 = next(r for r in results if r[0].contig_id == "contig_1")

    gene = next(f for f in feats1 if f.feature_type == "gene")
    cds = next(f for f in feats1 if f.feature_type == "CDS")
    assert cds.parent_id == gene.id
    assert cds.attributes["product"] == "fake test protein"


def test_parse_gff3_strand_and_attributes(tmp_path):
    gff_path = tmp_path / "test.gff3"
    gff_path.write_text(GFF3_TEXT)
    results = parse_gff3(gff_path, SEQUENCES)
    _, _, feats2 = next(r for r in results if r[0].contig_id == "contig_2")

    gene2 = feats2[0]
    assert gene2.strand == "-"
    assert gene2.attributes["Name"] == "fakeB"


def test_parse_gff3_raises_on_unreconciled_seqid(tmp_path):
    gff_path = tmp_path / "test.gff3"
    gff_path.write_text(GFF3_TEXT)

    with pytest.raises(SequenceReconciliationError) as exc_info:
        parse_gff3(gff_path, {"contig_1": SEQUENCES["contig_1"]})  # missing contig_2

    assert exc_info.value.unmatched_seqids == ["contig_2"]
    assert "contig_2" in str(exc_info.value)


def test_parse_gff3_ignores_comments_and_blank_lines(tmp_path):
    gff_path = tmp_path / "test.gff3"
    gff_path.write_text("# a comment\n\n" + GFF3_TEXT)
    results = parse_gff3(gff_path, SEQUENCES)
    assert len(results) == 2
