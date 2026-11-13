"""Synteny evidence, scoped to the partition_block gene block (PF02414,
PF02890, PF49 -- see gene_content.py).

Per the development plan, full orthogroup-based synteny needs a curated
reference set and an orthogroup-calling pipeline, neither of which exist yet
(Phase 3 reference curation hasn't happened). What's checkable right now,
with zero new reference data, is the structure of the one gene block
gene_content.py already locates: Casjens et al. 2000 and Stewart et al. 2001
(see gene_content.py's module docstring) describe PF02414/PF02890/PF49 as a
tight syntenic block, and that holds up directly against real GenBank
records -- checked against six B31 replicons (cp9, lp54, cp26, cp32-1, lp5,
lp28-1) before writing this module: wherever >=2 of the three genes are
present, they appear in the same 5'->3' transcription order (PF02414 ->
PF02890 -> PF49), on the same strand as each other, including lp28-1's one
case of the whole block inverted (still internally in that same order, just
read off the minus strand).

This is deliberately a narrower claim than "synteny evidence" in general --
hence method names "synteny_partition_block_blast"/"synteny_partition_block_
annotation" rather than bare "synteny", mirroring gene_content.py's own
_blast/_annotation split (kept separate because they're correlated views of
the same underlying fact, not independent votes) and leaving room for a
future, differently-named, broader orthogroup-based synteny method once
Phase 3 reference curation exists -- that module would be an addition here,
not a replacement.

Per the development plan's synteny caution: circular/rotated sequences and
biologically variable linear termini are NOT a concern for this particular
check, since the partition_block is an internal, non-terminal locus -- this
module only has to worry about order, strand, and spacing of three nearby
genes, not whole-replicon alignment or rotation.
"""
import tempfile
from pathlib import Path

from .gene_content import DEFAULT_DATABASE, locate_families_in_features, run_gene_content_blast
from ..models import EvidenceRecord, new_id

# 5'->3' transcription order, confirmed directly against real GenBank records
# (see module docstring) -- PF32 itself sits between pf02890 and pf49 in most
# of these plasmids but is excluded here, same as gene_content.py, since it
# lives in its own reference db.
CANONICAL_ORDER = ("pf02414", "pf02890", "pf49")

# Generous vs. the largest gap actually observed between consecutive genes in
# the six reference replicons checked (~800bp, spanning an intervening PF32
# copy): anything past this means real separation, not just "PF32 sits here
# too", so a gap this size is itself already evidence of a real structural
# difference, not stringency-tuning.
DEFAULT_MAX_GAP = 5000

# The longest of the three genes is pf02414 at ~1.1kb (see gene_content.py's
# reference extraction); a BLAST-merged query interval wider than this is not
# one gene, it's gene_content.run_gene_content_blast's interval-merging
# artifact when a query carries a DUPLICATED copy of a family (lp28-1's own
# duplicated block is exactly this case) -- the merge spans both copies and a
# "position" computed from it would be meaningless, so that family is
# excluded from the order check entirely rather than silently mis-placed.
MAX_BLAST_GENE_SPAN = 2000

GRADE_TO_STATUS = {
    "collinear": "hit",
    "rearranged": "below_threshold",
    "insufficient": "untested",
    "absent": "no_hit",
    "untested": "untested",
}


def classify_synteny(located: dict, *, max_gap: int = DEFAULT_MAX_GAP) -> tuple[str, dict]:
    """`located`: {family: {"start", "end", "strand"}} for families actually
    placed on the query. Returns (grade, details).

    - "absent": none of the three families located -- no evidence either way.
    - "insufficient": exactly one located -- can't assess order with one anchor.
    - "collinear": >=2 located, same strand, in canonical 5'->3' order, tightly spaced.
    - "rearranged": >=2 located but mixed strand, wrong order, or an oversized
      gap -- a real, actionable structural finding, not a weaker "hit".
    """
    found = [f for f in CANONICAL_ORDER if f in located]
    details = {"families_found": found}

    if len(found) == 0:
        return "absent", details
    if len(found) == 1:
        return "insufficient", details

    strands = {located[f]["strand"] for f in found}
    if len(strands) > 1:
        details["strands"] = {f: located[f]["strand"] for f in found}
        return "rearranged", details

    strand = strands.pop()
    actual_order = sorted(found, key=lambda f: located[f]["start"])
    expected_order = found if strand == "+" else list(reversed(found))
    details["strand"] = strand
    details["actual_order"] = actual_order
    details["expected_order"] = expected_order
    if actual_order != expected_order:
        return "rearranged", details

    gaps = [located[b]["start"] - located[a]["end"] for a, b in zip(actual_order, actual_order[1:])]
    details["gaps"] = gaps
    if any(gap > max_gap for gap in gaps):
        return "rearranged", details

    return "collinear", details


def _locate_from_blast_hits(hits: dict) -> tuple[dict, dict]:
    """`hits`: family -> best-hit metrics dict, as returned per-contig by
    run_gene_content_blast. Returns (located, excluded_with_reason)."""
    located = {}
    excluded = {}
    for family, best in hits.items():
        intervals = best.get("query_intervals") or []
        if not intervals:
            excluded[family] = "no query interval reported"
            continue
        start = min(iv[0] for iv in intervals)
        end = max(iv[1] for iv in intervals)
        if end - start > MAX_BLAST_GENE_SPAN:
            excluded[family] = (
                f"merged query span {end - start}bp exceeds {MAX_BLAST_GENE_SPAN}bp -- "
                "likely a duplicated locus merged into one hit, position ambiguous"
            )
            continue
        located[family] = {"start": start, "end": end, "strand": best["query_strand"]}
    return located, excluded


def synteny_partition_block_blast_evidence(sequence_record, sequence: str, *, analysis_run_id: str,
                                            fasta_path=None, database=DEFAULT_DATABASE,
                                            blast_manager=None, threads: int = 4,
                                            max_gap: int = DEFAULT_MAX_GAP) -> list[EvidenceRecord]:
    """One EvidenceRecord, method="synteny_partition_block_blast", from a
    fresh blastx of `sequence` against partition_block (see gene_content.py).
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
    located, excluded = _locate_from_blast_hits(hits)
    grade, details = classify_synteny(located, max_gap=max_gap)
    if excluded:
        details["excluded"] = excluded

    return [EvidenceRecord(
        id=new_id("ev"), analysis_run_id=analysis_run_id, sequence_id=sequence_record.id,
        assembly_id=sequence_record.assembly_id or "", contig_id=sequence_record.contig_id or "",
        method="synteny_partition_block_blast", status=GRADE_TO_STATUS[grade],
        metrics={"grade": grade, **details},
    )]


def synteny_partition_block_annotation_evidence(sequence_record, features, *, analysis_run_id: str,
                                                 max_gap: int = DEFAULT_MAX_GAP) -> list[EvidenceRecord]:
    """One EvidenceRecord, method="synteny_partition_block_annotation", read
    directly from an already-annotated genome's own Feature records.
    """
    by_family, any_pfam_seen = locate_families_in_features(features)
    located = {family: {"start": feature.start, "end": feature.end, "strand": feature.strand}
               for family, feature in by_family.items()}

    if not located and not any_pfam_seen:
        grade = "untested"
        details = {"families_found": [], "reason": "annotation has no Pfam-tagged features to check against"}
    else:
        grade, details = classify_synteny(located, max_gap=max_gap)

    return [EvidenceRecord(
        id=new_id("ev"), analysis_run_id=analysis_run_id, sequence_id=sequence_record.id,
        assembly_id=sequence_record.assembly_id or "", contig_id=sequence_record.contig_id or "",
        method="synteny_partition_block_annotation", status=GRADE_TO_STATUS[grade],
        metrics={"grade": grade, **details},
    )]
