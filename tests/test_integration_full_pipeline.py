"""End-to-end integration check: every evidence source built so far (legacy
PF32/WP adapter, terminal/topology, circularization placeholder, gene-content
BLAST, gene-content annotation, partition_block synteny BLAST/annotation,
completeness), run together on real contigs from the bundled B31 genome,
sharing one SequenceRecord per contig (so everything dedupes under the same
content hash, as Phase 1's store was designed for), persisted through the
real EvidenceStore + SQLite index, and queried back.

This is not a replacement for each module's own unit tests -- it's a
regression net for the thing none of those can catch alone: that all these
independently-built pieces still cohere when run together on one dataset.
"""
import logging
import sys
import urllib.request
from pathlib import Path

import pandas as pd
import pytest
from Bio import SeqIO

from plasmid_caller import main as pc
from plasmid_caller.evidence import (
    adapt_contig,
    annotation_gene_content_evidence,
    circularization_evidence,
    completeness_evidence,
    gene_content_evidence,
    synteny_partition_block_annotation_evidence,
    synteny_partition_block_blast_evidence,
    terminal_evidence,
)
from plasmid_caller.ingest.gbff import parse_gbff
from plasmid_caller.models import AnalysisRun, SequenceRecord, new_id, sequence_hash
from plasmid_caller.store import EvidenceStore, index

TEST_DATA = Path(__file__).resolve().parents[1] / "src" / "plasmid_caller" / "test_data"
TEST_FASTA = TEST_DATA / "GCF_000008685.2_ASM868v2_genomic.fna"

CONTIGS_OF_INTEREST = {
    "NC_001857.2": {"plasmid": "lp54", "gbff_accession": "AE000790.2"},
    "NC_001903.1": {"plasmid": "cp26", "gbff_accession": "AE000792.1"},
}


@pytest.fixture(scope="module")
def baseline_summary():
    """Real CLI run against the bundled genome -- same fixture pattern as
    test_legacy_adapter.py, including the logger save/restore that fixture
    needed (see its own comment for why)."""
    import tempfile

    output_dir = Path(tempfile.mkdtemp(prefix="integration_pipeline_"))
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


@pytest.fixture(scope="module")
def contig_sequences():
    return {r.id: str(r.seq) for r in SeqIO.parse(TEST_FASTA, "fasta")}


@pytest.fixture(scope="module")
def contig_features(tmp_path_factory):
    """Real GBFF-derived Features for each contig of interest, fetched fresh."""
    out = {}
    tmp_dir = tmp_path_factory.mktemp("gbff_cache")
    for contig_id, info in CONTIGS_OF_INTEREST.items():
        path = tmp_dir / f"{info['gbff_accession']}.gbff"
        url = (f"https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi"
               f"?db=nuccore&id={info['gbff_accession']}&rettype=gb&retmode=text")
        try:
            urllib.request.urlretrieve(url, path)
        except Exception as exc:
            pytest.skip(f"network unavailable: {exc}")
        _, _, features = parse_gbff(path)[0]
        out[contig_id] = features
    return out


def test_full_pipeline_coheres_across_every_evidence_source(
    tmp_path, baseline_summary, contig_sequences, contig_features,
):
    store = EvidenceStore(tmp_path / "store")
    run = AnalysisRun(id=new_id("run"), dataset_label="integration-test",
                       resolver_version="legacy-decide_call-v1", status="done")
    store.save("analysis_run", run)

    by_assembly_id = {}
    results_by_contig = {}

    for contig_id, info in CONTIGS_OF_INTEREST.items():
        row = baseline_summary[baseline_summary["contig_id"] == contig_id].iloc[0]
        seq = contig_sequences[contig_id]

        # One SequenceRecord per contig, shared across every generator below,
        # so they all dedupe under the exact same content hash.
        sequence_record = SequenceRecord(
            id=sequence_hash(seq), length=len(seq), source="fasta",
            assembly_id="GCF_000008685.2", contig_id=contig_id,
        )
        store.save("sequence", sequence_record)
        by_assembly_id[info["plasmid"]] = sequence_record

        legacy_seq_record, legacy_evidence, classification = adapt_contig(
            row, analysis_run_id=run.id, sequence=seq,
        )
        assert legacy_seq_record.id == sequence_record.id, "legacy adapter must hash to the same id"

        terminal_ev = terminal_evidence(sequence_record, seq, analysis_run_id=run.id)
        circ_ev = circularization_evidence(sequence_record, seq, analysis_run_id=run.id)
        gc_blast_ev = gene_content_evidence(sequence_record, seq, analysis_run_id=run.id)
        gc_annot_ev = annotation_gene_content_evidence(
            sequence_record, contig_features[contig_id], analysis_run_id=run.id,
        )
        syn_blast_ev = synteny_partition_block_blast_evidence(sequence_record, seq, analysis_run_id=run.id)
        syn_annot_ev = synteny_partition_block_annotation_evidence(
            sequence_record, contig_features[contig_id], analysis_run_id=run.id,
        )
        completeness_ev = completeness_evidence(sequence_record, terminal_ev, analysis_run_id=run.id)

        all_evidence = (legacy_evidence + terminal_ev + circ_ev + gc_blast_ev + gc_annot_ev
                         + syn_blast_ev + syn_annot_ev + completeness_ev)
        for ev in all_evidence:
            assert ev.sequence_id == sequence_record.id
            store.save("evidence", ev)
        store.save("classification", classification)

        results_by_contig[info["plasmid"]] = {
            "classification": classification,
            "evidence_by_method": {},
        }
        for ev in all_evidence:
            results_by_contig[info["plasmid"]]["evidence_by_method"].setdefault(ev.method, []).append(ev)

    # --- Cross-checks against what we already independently know about these two contigs ---

    lp54 = results_by_contig["lp54"]
    assert lp54["classification"].major_family == "lp54"
    terminal_by_end = {e.metrics["end"]: e for e in lp54["evidence_by_method"]["terminal"]}
    assert terminal_by_end["5p"].metrics["grade"] == "resolved"
    # The 3' end has no box3 match at all (not even elsewhere in the search
    # window) -- "absent" is the honest grade. (An earlier version of this
    # assertion expected "internal" here, attributed to real telomere
    # mosaicism; that was actually a false positive from the "elsewhere"
    # fallback search allowing a 1-mismatch match across the whole ~1000bp
    # window -- see terminal.py's BOX3_ELSEWHERE_MAX_MISMATCHES and the
    # Phase 3 reference-pool survey that surfaced it. Fixed to require an
    # exact match there, which flips this specific case to "absent".)
    assert terminal_by_end["3p"].metrics["grade"] == "absent"
    gc_blast_by_family = {e.metrics["family"]: e for e in lp54["evidence_by_method"]["gene_content_blast"]}
    # lp54's own pf02414 copy (BB_A18) is a known pseudogene, so BLAST finds a
    # legitimate lower-identity cross-plasmid hit instead of a self-match.
    assert gc_blast_by_family["pf02414"].status == "hit"
    assert "lp54" not in gc_blast_by_family["pf02414"].target_reference_id
    assert gc_blast_by_family["pf49"].status == "hit"
    gc_annot_by_family = {e.metrics["family"]: e for e in lp54["evidence_by_method"]["gene_content_annotation"]}
    assert gc_annot_by_family["pf02414"].metrics["pseudo"] is True  # BB_A18, the known pseudogene
    # Both synteny methods see the block intact and canonically ordered on lp54,
    # independent of the pf02414 pseudogene above -- a dead gene hasn't moved.
    assert lp54["evidence_by_method"]["synteny_partition_block_blast"][0].metrics["grade"] == "collinear"
    assert lp54["evidence_by_method"]["synteny_partition_block_annotation"][0].metrics["grade"] == "collinear"
    # lp54's 3' end is "absent" (not both resolved), so with no topology_claim set
    # here, completeness can't tell that apart from a circular replicon that was
    # never going to have termini -- "untested" is the honest call.
    lp54_completeness = lp54["evidence_by_method"]["completeness"][0]
    assert lp54_completeness.status == "untested"
    assert lp54_completeness.metrics["grade"] == "untested"

    cp26 = results_by_contig["cp26"]
    assert cp26["classification"].major_family == "cp26"
    gc_annot_cp26 = {e.metrics["family"]: e for e in cp26["evidence_by_method"]["gene_content_annotation"]}
    assert gc_annot_cp26["pf02890"].metrics["pseudo"] is True  # BB_B11, the known pseudogene
    assert gc_annot_cp26["pf02414"].metrics["pseudo"] is False
    assert cp26["evidence_by_method"]["synteny_partition_block_blast"][0].metrics["grade"] == "collinear"
    assert cp26["evidence_by_method"]["synteny_partition_block_annotation"][0].metrics["grade"] == "collinear"
    # cp26 is circular (no telomeres expected at all) -- both ends genuinely show
    # "absent", and without a declared topology_claim that's still "untested" here
    # too, exactly the ambiguity completeness.py's docstring describes.
    cp26_completeness = cp26["evidence_by_method"]["completeness"][0]
    assert cp26_completeness.status == "untested"
    assert cp26_completeness.metrics["terminal_grades"] == {"5p": "absent", "3p": "absent"}

    # --- Store + index round-trip: everything just written is queryable back ---
    db_path = tmp_path / "index.sqlite3"
    index.rebuild(store, db_path)
    conn = index.connect(db_path)
    try:
        lp54_id = by_assembly_id["lp54"].id
        seq_evidence_count = conn.execute(
            "SELECT COUNT(*) FROM evidence WHERE sequence_id = ?", (lp54_id,)
        ).fetchone()[0]
        # pf32 + wp (legacy) + terminal x2 + circularization + gene_content_blast x3
        # + gene_content_annotation x3 + synteny_partition_block_blast + _annotation
        # + completeness = 14 records for this one contig.
        assert seq_evidence_count == 14

        methods_present = {
            row["method"] for row in
            conn.execute("SELECT DISTINCT method FROM evidence WHERE sequence_id = ?", (lp54_id,))
        }
        assert methods_present == {
            "pf32", "wp", "terminal", "circularization",
            "gene_content_blast", "gene_content_annotation",
            "synteny_partition_block_blast", "synteny_partition_block_annotation",
            "completeness",
        }

        classifications = conn.execute(
            "SELECT * FROM classifications WHERE sequence_id = ?", (lp54_id,)
        ).fetchall()
        assert len(classifications) == 1
        assert classifications[0]["major_family"] == "lp54"
    finally:
        conn.close()
