"""Gene-content evidence: presence, identity, and copy number of the three
partition_block genes (PF02414, PF02890, PF49; see db/partition_block/ and
tools/build_partition_block_db.py) against a query sequence.

These are NOT broadly-conserved genes with no family signal -- pairwise
identity among the 58 reference sequences showed real structure correlated
with plasmid-family relationships (e.g. cp32-1 vs cp32-3 at 97.5% identity
on PF02414, vs. a genome-wide median of 36.3%; see the commit history for
the full breakdown). So a query's best-hit identity pattern across these
three genes is treated as a genuine, independent identity signal here --
same spirit as PF32/WP, just gene-level rather than whole-replicon.

Two independent ways to find them, kept as distinct EvidenceRecord methods
rather than merged: gene_content_evidence() (method="gene_content_blast")
blastx's the raw sequence against the partition_block reference db;
annotation_gene_content_evidence() (method="gene_content_annotation") reads
an already-annotated genome's own Feature records directly, no BLAST
involved. Keeping them separate matters because they're correlated, not
independent, signals of the same underlying fact -- the development plan
warns against a resolver treating correlated signals as independent votes.

This module only ever produces EvidenceRecords. It does not touch
scoring.decide_call() or Classification -- per the development plan's
guardrail, combining this evidence into an actual verdict is resolver work
(Phase 5), not something to fold into the legacy call path yet.
"""
import re
import tempfile
from pathlib import Path

from Bio.Blast import NCBIXML
from intervaltree import IntervalTree

from ..blast_manager import BlastManager
from ..models import EvidenceRecord, new_id

DEFAULT_DATABASE = Path(__file__).resolve().parents[1] / "db" / "partition_block" / "partition_block"
FAMILIES = ("pf02414", "pf02890", "pf49")
DEFAULT_MIN_IDENTITY = 40.0
DEFAULT_MIN_COVERAGE = 50.0

# Pfam domain accession -> family name, the same mapping tools/build_partition_block_db.py
# uses to build the reference set in the first place (PF01656/PF32 excluded: that family
# stays in its own db/pf32/, see the partition_block commit for why). Canonical home for
# this mapping is here; the build script imports it rather than keeping its own copy.
FAMILY_BY_PFAM = {"PF02414": "pf02414", "PF02890": "pf02890", "PF01672": "pf49"}


def _family_from_hit_id(hit_id: str) -> str | None:
    """Reference headers are "{locus}_B31_{plasmid}_{FAMILY}_X"."""
    parts = hit_id.strip().split("_")
    if len(parts) < 2:
        return None
    candidate = parts[-2].lower()
    return candidate if candidate in FAMILIES else None


def _hsp_metrics(alignment) -> dict:
    """Percent identity and REFERENCE (subject) coverage for one blastx alignment.

    Coverage here is deliberately subject-relative, not query-relative: the
    query is a whole contig (tens of kb) and the reference is one short gene
    (a few hundred aa), so "what fraction of the query did this cover" would
    be meaningless noise (~1-3% for a perfect gene match). What matters is
    whether the full reference gene was found, i.e. coverage of `alignment`
    itself (whose .length is the reference protein's length) -- the inverse
    of main.py's calculate_percent_identity_and_coverage, which is query-
    relative because there the query and subject are comparable whole-
    replicon scales. Deliberately duplicated rather than imported: importing
    main.py runs its module-level BlastManager path resolution as an import
    side effect, which this module has no business triggering just by being
    imported.
    """
    total_identities = 0
    total_alignment_length = 0
    query_intervals = IntervalTree()
    subject_intervals = IntervalTree()
    for hsp in alignment.hsps:
        total_identities += hsp.identities
        total_alignment_length += hsp.align_length
        qs, qe = sorted([hsp.query_start, hsp.query_end])
        query_intervals.addi(qs, qe)
        ss, se = sorted([hsp.sbjct_start, hsp.sbjct_end])
        subject_intervals.addi(ss, se)
    query_intervals.merge_overlaps()
    subject_intervals.merge_overlaps()
    identity = (100.0 * total_identities / total_alignment_length) if total_alignment_length else 0.0
    subject_covered = sum(iv.length() for iv in subject_intervals)
    reference_length = alignment.length or 1
    # blastx frame sign gives the query strand this hit reads on; all HSPs of one
    # alignment share it in practice (even the lp28-1 duplicated-locus pathology in
    # synteny.py's own commit notes showed consistent sign across its merged HSPs),
    # so the first HSP's sign is representative without averaging/voting.
    query_strand = "+" if alignment.hsps[0].frame[0] > 0 else "-"
    return {
        "percent_identity": identity,
        "coverage_percent": 100.0 * subject_covered / reference_length,
        "query_covered_length": sum(iv.length() for iv in query_intervals),
        "query_intervals": [[iv.begin, iv.end] for iv in query_intervals],
        "query_strand": query_strand,
    }


def run_gene_content_blast(fasta_path, *, database=DEFAULT_DATABASE, blast_manager=None,
                            threads: int = 4, evalue: str = "1e-10",
                            max_target_seqs: int = 60) -> dict:
    """blastx `fasta_path` against partition_block.

    Returns {contig_id: {family: {percent_identity, query_covered_length,
    query_intervals, coverage_percent, copy_number, target_reference_id}}},
    one entry per family actually hit -- a family with zero hits for a
    contig is simply absent from that contig's dict.

    `max_target_seqs` defaults above the db's total sequence count (58):
    with it too low, one family's hits can fill every slot for a query and
    silently hide the other two families' hits entirely -- the same
    "cap cuts off the best hit" failure mode main.py's WP_MAX_TARGET_SEQS
    comment already documents, just with family instead of per-reference
    hits competing for the slots.
    """
    blast_manager = blast_manager or BlastManager()
    with tempfile.NamedTemporaryFile(suffix=".xml", delete=False) as tmp:
        out_path = tmp.name
    try:
        blast_manager.run_blast_command(
            "blastx", query=str(fasta_path), db=str(database), out=out_path,
            evalue=evalue, outfmt="5", max_target_seqs=str(max_target_seqs), num_threads=str(threads),
        )
        results = {}
        with open(out_path) as handle:
            for record in NCBIXML.parse(handle):
                contig_id = record.query.split()[0]
                best_by_family = {}
                counts = {fam: 0 for fam in FAMILIES}
                for aln in record.alignments:
                    # The db wasn't built with -parse_seqids, so hit_id is a generic
                    # "gnl|BL_ORD_ID|N" ordinal; the real header is in hit_def.
                    reference_id = aln.hit_def.strip()
                    family = _family_from_hit_id(reference_id)
                    if not family:
                        continue
                    counts[family] += 1
                    metrics = _hsp_metrics(aln)
                    metrics["target_reference_id"] = reference_id
                    existing = best_by_family.get(family)
                    if existing is None or metrics["percent_identity"] > existing["percent_identity"]:
                        best_by_family[family] = metrics
                for family, best in best_by_family.items():
                    best["copy_number"] = counts[family]
                results[contig_id] = best_by_family
        return results
    finally:
        Path(out_path).unlink(missing_ok=True)


def gene_content_evidence(sequence_record, sequence: str, *, analysis_run_id: str,
                           fasta_path=None, database=DEFAULT_DATABASE, blast_manager=None,
                           min_identity: float = DEFAULT_MIN_IDENTITY,
                           min_coverage: float = DEFAULT_MIN_COVERAGE,
                           threads: int = 4) -> list[EvidenceRecord]:
    """One EvidenceRecord per partition_block family (pf02414, pf02890, pf49).

    Needs a real BLAST run, so unlike terminal/circularization evidence this
    writes `sequence` to a temp FASTA unless `fasta_path` (an existing FASTA
    containing this exact sequence) is given, to avoid a redundant write when
    the caller already has one on disk.
    """
    cleanup = False
    if fasta_path is None:
        tmp = tempfile.NamedTemporaryFile(mode="w", suffix=".fna", delete=False)
        tmp.write(f">{sequence_record.contig_id or sequence_record.id}\n{sequence}\n")
        tmp.close()
        fasta_path = tmp.name
        cleanup = True
    try:
        per_contig = run_gene_content_blast(fasta_path, database=database,
                                             blast_manager=blast_manager, threads=threads)
    finally:
        if cleanup:
            Path(fasta_path).unlink(missing_ok=True)

    hits = next(iter(per_contig.values()), {})

    records = []
    for family in FAMILIES:
        best = hits.get(family)
        if best is None:
            status, metrics, target_reference_id = "no_hit", {"family": family}, None
        else:
            best = dict(best)
            target_reference_id = best.pop("target_reference_id")
            passes = best["percent_identity"] >= min_identity and best["coverage_percent"] >= min_coverage
            status = "hit" if passes else "below_threshold"
            metrics = {"family": family, **best}
        records.append(EvidenceRecord(
            id=new_id("ev"), analysis_run_id=analysis_run_id, sequence_id=sequence_record.id,
            assembly_id=sequence_record.assembly_id or "", contig_id=sequence_record.contig_id or "",
            method="gene_content_blast", status=status, target_reference_id=target_reference_id,
            metrics=metrics,
        ))
    return records


def _pfam_ids_in(text: str) -> list[str]:
    return re.findall(r"PF\d{5}", text or "")


def locate_families_in_features(features) -> tuple[dict, bool]:
    """Find each partition_block family's feature in an already-annotated
    genome's own Feature records, by Pfam domain match in product/note text
    (the same signal tools/build_partition_block_db.py used to build the
    reference set) -- no BLAST involved.

    Returns (by_family: {family: Feature}, any_pfam_seen). Pulled out of
    annotation_gene_content_evidence so synteny.py's annotation-based synteny
    check can locate the same three genes the same way, rather than
    re-deriving family identity from the annotation text a second time.
    """
    by_family = {}
    any_pfam_seen = False
    for feature in features:
        if feature.feature_type not in ("CDS", "gene"):
            continue
        text = " ".join(str(v) for v in feature.attributes.values())
        for pfam_id in _pfam_ids_in(text):
            any_pfam_seen = True
            family = FAMILY_BY_PFAM.get(pfam_id)
            if not family or family in by_family:
                continue
            by_family[family] = feature
    return by_family, any_pfam_seen


def annotation_gene_content_evidence(sequence_record, features, *,
                                      analysis_run_id: str) -> list[EvidenceRecord]:
    """One EvidenceRecord per partition_block family, read directly from an
    already-annotated genome's own Feature records -- no BLAST involved.

    This is a deliberately separate method ("gene_content_annotation") from
    the BLAST-based gene_content_blast, not a fallback or a merge: per the
    development plan's warning against treating correlated sequence-based
    signals as independent votes, keeping them distinctly labeled lets a
    future resolver weigh them appropriately instead of double-counting
    agreement between two views of the same evidence.

    An annotation using different conventions (no Pfam hits recorded, a
    different gene-naming scheme entirely) will legitimately show everything
    as "untested", not "no_hit": the absence of a Pfam-tagged annotation is
    not the same as evidence the gene itself is absent.
    """
    by_family, any_pfam_seen = locate_families_in_features(features)

    records = []
    for family in FAMILIES:
        feature = by_family.get(family)
        if feature is None:
            status = "no_hit" if any_pfam_seen else "untested"
            metrics = {"family": family}
            if not any_pfam_seen:
                metrics["reason"] = "annotation has no Pfam-tagged features to check against"
        else:
            is_pseudo = feature.attributes.get("pseudo") is True
            status = "below_threshold" if is_pseudo else "hit"
            metrics = {
                "family": family,
                "feature_type": feature.feature_type,
                "locus_tag": feature.attributes.get("locus_tag"),
                "pseudo": is_pseudo,
                "start": feature.start,
                "end": feature.end,
                "strand": feature.strand,
            }
        records.append(EvidenceRecord(
            id=new_id("ev"), analysis_run_id=analysis_run_id, sequence_id=sequence_record.id,
            assembly_id=sequence_record.assembly_id or "", contig_id=sequence_record.contig_id or "",
            method="gene_content_annotation", status=status,
            target_reference_id=(feature.id if feature is not None else None),
            metrics=metrics,
        ))
    return records
