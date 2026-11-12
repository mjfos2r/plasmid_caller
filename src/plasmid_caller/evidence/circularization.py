"""Circularization/topology evidence: placeholder.

Per the development plan, real circular-junction support needs reads or an
assembly graph, not a finished FASTA alone -- and that's not a guess, it was
checked: a start-vs-end sequence overlap scan against the whole WP reference
database (1161 sequences) found no signal in either direction. The 475
circular (cp) references -- the true-positive group for that check -- showed
no better than ~55% max identity between their start and end, statistically
indistinguishable from the 576 linear (lp) and 110 chromosome sequences'
background (~45-46% median). The likely reason: unlike hairpin telomeres,
a circular assembly's redundant closure overlap is conventionally trimmed
by the submitter before deposition (the record is marked
topology=circular in its metadata instead), so there's nothing left in a
finished FASTA to detect this way.

Graph-based circular-junction detection (an assembly-graph apex/self-link,
analogous to the telomere apex topology in clean_gfa.py) is real future
work, scoped out for the same reason the graph-based telomere path was:
it's a different branch of work (GFA parsing), not something to fold in
here. Until then, this generator honestly reports "untested" rather than
guessing at FASTA-only heuristics with no demonstrated signal.
"""
from ..models import EvidenceRecord, new_id


def circularization_evidence(sequence_record, sequence: str, *, analysis_run_id: str,
                              reads=None, assembly_graph=None) -> list[EvidenceRecord]:
    """One EvidenceRecord, method="circularization", always status="untested" for now.

    `reads` and `assembly_graph` are accepted but unused -- they mark where
    real graph/read-based circular-junction evidence would plug in once that
    work happens; passing them today changes nothing.
    """
    reason = "No validated FASTA-only circularization signal; needs reads or an assembly graph."
    return [EvidenceRecord(
        id=new_id("ev"),
        analysis_run_id=analysis_run_id,
        sequence_id=sequence_record.id,
        assembly_id=sequence_record.assembly_id or "",
        contig_id=sequence_record.contig_id or "",
        method="circularization",
        status="untested",
        metrics={"reason": reason},
    )]
