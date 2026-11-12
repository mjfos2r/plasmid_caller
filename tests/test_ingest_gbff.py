from pathlib import Path

from Bio.Seq import Seq
from Bio.SeqFeature import FeatureLocation, SeqFeature
from Bio.SeqRecord import SeqRecord

from plasmid_caller.ingest.gbff import parse_gbff
from plasmid_caller.models import sequence_hash


def _write_synthetic_gbff(path, *, topology="circular"):
    """Build a small, format-valid GenBank flatfile via Biopython itself
    (rather than hand-formatting flatfile text, which is easy to get subtly
    wrong) -- one CDS, one standalone pseudogene, one source feature."""
    seq = Seq("ATG" + "ACG" * 30 + "TAA" + "CCCC" * 10 + "GGGG" * 5)
    record = SeqRecord(seq, id="TEST001.1", name="TEST001", description="Synthetic test plasmid")
    record.annotations["molecule_type"] = "DNA"
    record.annotations["topology"] = topology
    record.annotations["sequence_version"] = 1

    record.features.append(SeqFeature(FeatureLocation(0, len(seq)), type="source",
                                       qualifiers={"organism": ["Testus fakeii"]}))
    record.features.append(SeqFeature(FeatureLocation(0, 96, strand=1), type="gene",
                                       qualifiers={"locus_tag": ["TEST_0001"]}))
    record.features.append(SeqFeature(FeatureLocation(0, 96, strand=1), type="CDS",
                                       qualifiers={"locus_tag": ["TEST_0001"], "gene": ["fakeA"],
                                                   "product": ["fake test protein"]}))
    # A standalone pseudogene: gene feature only, no matching CDS.
    record.features.append(SeqFeature(FeatureLocation(96, 136, strand=-1), type="gene",
                                       qualifiers={"locus_tag": ["TEST_0002"], "pseudo": [""],
                                                   "note": ["frameshifted, test fixture"]}))

    from Bio import SeqIO
    SeqIO.write(record, str(path), "genbank")
    return seq


def test_parse_gbff_builds_sequence_record_with_topology_claim(tmp_path):
    gbff_path = tmp_path / "synthetic.gbff"
    seq = _write_synthetic_gbff(gbff_path, topology="circular")

    results = parse_gbff(gbff_path, assembly_id="asmX")
    assert len(results) == 1
    sequence_record, annotation_set, features = results[0]

    assert sequence_record.id == sequence_hash(str(seq))
    assert sequence_record.length == len(seq)
    assert sequence_record.source == "gbff"
    assert sequence_record.assembly_id == "asmX"
    assert sequence_record.contig_id == "TEST001.1"
    assert sequence_record.topology_claim == "circular"

    assert annotation_set.source == "gbff"
    assert annotation_set.sequence_id == sequence_record.id


def test_parse_gbff_skips_redundant_gene_feature_but_keeps_pseudogene(tmp_path):
    gbff_path = tmp_path / "synthetic.gbff"
    _write_synthetic_gbff(gbff_path)
    _, _, features = parse_gbff(gbff_path)[0]

    by_locus = {f.attributes.get("locus_tag"): f for f in features}

    # TEST_0001 has both a gene and a CDS feature; only the CDS should survive.
    assert by_locus["TEST_0001"].feature_type == "CDS"
    assert by_locus["TEST_0001"].attributes["gene"] == "fakeA"
    assert by_locus["TEST_0001"].attributes["product"] == "fake test protein"
    assert sum(1 for f in features if f.attributes.get("locus_tag") == "TEST_0001") == 1

    # TEST_0002 has no CDS at all -- its standalone gene feature must survive,
    # exactly how a real pseudogene is represented (see partition_block's
    # pseudogenes.json for the real-world case this covers).
    assert by_locus["TEST_0002"].feature_type == "gene"
    assert by_locus["TEST_0002"].attributes["pseudo"] is True
    assert by_locus["TEST_0002"].strand == "-"


def test_parse_gbff_excludes_source_feature(tmp_path):
    gbff_path = tmp_path / "synthetic.gbff"
    _write_synthetic_gbff(gbff_path)
    _, _, features = parse_gbff(gbff_path)[0]
    assert all(f.feature_type != "source" for f in features)


def test_parse_gbff_topology_claim_is_none_when_undeclared(tmp_path):
    gbff_path = tmp_path / "synthetic.gbff"
    _write_synthetic_gbff(gbff_path, topology="")
    sequence_record, _, _ = parse_gbff(gbff_path)[0]
    assert sequence_record.topology_claim is None


def test_parse_gbff_handles_multiple_records_in_one_file(tmp_path):
    gbff_path = tmp_path / "multi.gbff"
    with open(gbff_path, "w") as out:
        for i in range(2):
            single = tmp_path / f"single_{i}.gbff"
            _write_synthetic_gbff(single)
            out.write(single.read_text())

    results = parse_gbff(gbff_path)
    assert len(results) == 2
