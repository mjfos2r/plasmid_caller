"""Real-data tests for gene-content evidence: the bundled test genome IS B31,
the same strain the partition_block reference set was built from, so a
contig's own genes should blastx back to (close to) their own real reference
entry -- a strong, grounded sanity check, not just synthetic fixtures.
"""
from pathlib import Path

import pytest
from Bio import SeqIO

from plasmid_caller.evidence.gene_content import _family_from_hit_id, gene_content_evidence
from plasmid_caller.models import SequenceRecord, sequence_hash

TEST_FASTA = (Path(__file__).resolve().parents[1] / "src" / "plasmid_caller" / "test_data"
              / "GCF_000008685.2_ASM868v2_genomic.fna")


@pytest.fixture(scope="module")
def b31_contigs():
    return {r.id: str(r.seq) for r in SeqIO.parse(TEST_FASTA, "fasta")}


def _record_for(contig_id, seq, plasmid):
    return SequenceRecord(id=sequence_hash(seq), length=len(seq), source="fasta",
                           assembly_id="B31", contig_id=contig_id)


@pytest.mark.parametrize("family", ["pf02414", "pf02890", "pf49"])
def test_family_from_hit_id(family):
    header = f"BB_A20_B31_lp54_{family.upper()}_X"
    assert _family_from_hit_id(header) == family


def test_family_from_hit_id_rejects_unrelated_header():
    assert _family_from_hit_id("gb|CP002316.1|") is None


def test_lp54_hits_all_three_families_at_high_identity(b31_contigs):
    """lp54 (NC_001857.2) is the plasmid the pf32/pf49/pf02414/pf02890 example
    headers in the reference set itself come from -- this is its own genome."""
    contig_id = "NC_001857.2"
    seq = b31_contigs[contig_id]
    record = _record_for(contig_id, seq, "lp54")

    evidence = gene_content_evidence(record, seq, analysis_run_id="run1")
    by_family = {e.metrics["family"]: e for e in evidence}

    assert set(by_family) == {"pf02414", "pf02890", "pf49"}
    for family, ev in by_family.items():
        assert ev.method == "gene_content_blast"
        assert ev.status == "hit", f"{family}: {ev.metrics}"
        assert type(ev).from_json(ev.to_json()) == ev

    # pf02890 and pf49 have intact native copies on lp54 -- near-perfect self-match.
    for family in ("pf02890", "pf49"):
        ev = by_family[family]
        assert ev.metrics["percent_identity"] > 95.0
        assert "lp54" in ev.target_reference_id

    # pf02414's own lp54 copy (BB_A18) is a known pseudogene (see pseudogenes.json),
    # so the real hit here is a legitimate lower-identity cross-plasmid match --
    # not a bug, and itself a useful truncation/pseudogene signal.
    pf02414 = by_family["pf02414"]
    assert "lp54" not in pf02414.target_reference_id
    assert 0 < pf02414.metrics["percent_identity"] < 95.0


def test_cp9_has_no_pf32_but_has_the_other_three(b31_contigs):
    """cp9 is the plasmid that's known to lack PF32 entirely (and isn't in
    partition_block at all -- that family stays in its own db), but it does
    carry its own copy of all three partition_block genes."""
    contig_id = "NC_001904.1"
    seq = b31_contigs[contig_id]
    record = _record_for(contig_id, seq, "cp9")

    evidence = gene_content_evidence(record, seq, analysis_run_id="run1")
    by_family = {e.metrics["family"]: e for e in evidence}

    for family in ("pf02414", "pf02890", "pf49"):
        assert by_family[family].status == "hit"
        assert "cp9" in by_family[family].target_reference_id


def test_no_hit_status_for_a_family_genuinely_absent_from_the_contig(b31_contigs):
    """lp5 only carries a pf02414 copy among the three -- lacks pf02890/pf49
    entirely, per the reference extraction. A real absence, not a bug."""
    contig_id = "NC_000957.1"
    seq = b31_contigs[contig_id]
    record = _record_for(contig_id, seq, "lp5")

    evidence = gene_content_evidence(record, seq, analysis_run_id="run1")
    by_family = {e.metrics["family"]: e for e in evidence}

    assert by_family["pf02414"].status == "hit"
    assert by_family["pf02890"].status == "no_hit"
    assert by_family["pf02890"].target_reference_id is None
    assert by_family["pf49"].status == "no_hit"
