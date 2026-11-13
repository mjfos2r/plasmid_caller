"""Completeness evidence: integrates OTHER evidence records into one
observation about whether a sequence looks like a whole, untruncated
replicon -- the last item in the development plan's Phase 4 implementation
order, deliberately built last because it consumes terminal.py's output
rather than the raw sequence.

Per the architectural guardrails, this must not re-derive terminal evidence
itself (recomputation should stay selective) and must not conflate identity
with completeness (an `lp28-1` call doesn't by itself establish a complete
linear replicon) -- so this module only ever looks at topology_claim and
already-computed terminal EvidenceRecords, nothing else.

Circular completeness, by design decision: circularization.py is honestly
"untested" for every sequence today (no FASTA-only circular-junction signal
exists yet -- see that module). Rather than block all circular completeness
calls on that, the deliberate choice here is to trust SequenceRecord's own
topology_claim="circular" (e.g. a GBFF LOCUS line) as sufficient on its own.
That is a real trade-off, not a free lunch: it leans on submitter/assembler
metadata this codebase otherwise treats as a claim, not an established fact
(see SequenceRecord's own docstring) -- so a wrong topology_claim reads
straight through as a wrong completeness call, with no independent check.
Revisit this once circularization.py has a real graph/read-based signal to
cross-check against.

A note on "absent" termini: box3 (see terminal.py) is a LINEAR-specific
telomere motif. A circular molecule has no termini at all, so an "absent"
or "internal" terminal grade on a sequence with NO declared topology is not
evidence of truncation -- it is equally consistent with "this is actually
circular and telomeres were never expected here". Only a declared
topology_claim="linear" licenses reading a bad terminal grade as a defect;
without one, this module reports "untested" rather than guessing which
case it is.
"""
from ..models import EvidenceRecord, new_id

GRADE_TO_STATUS = {
    "complete": "hit",
    "incomplete": "below_threshold",
    "untested": "untested",
}


def _end_grades(terminal_evidence) -> dict:
    return {r.metrics["end"]: r.metrics.get("grade") for r in terminal_evidence if r.method == "terminal"}


def classify_completeness(topology_claim: str | None, terminal_evidence) -> tuple[str, dict]:
    """(grade, details) -- grade is "complete" | "incomplete" | "untested"."""
    ends = _end_grades(terminal_evidence)
    grades = (ends.get("5p"), ends.get("3p"))
    details = {"topology_claim": topology_claim, "terminal_grades": ends}

    if topology_claim == "circular":
        details["basis"] = "topology_claim"
        return "complete", details

    both_resolved = grades == ("resolved", "resolved")
    any_bad = any(g in ("internal", "absent") for g in grades)

    if topology_claim == "linear":
        details["basis"] = "terminal_evidence"
        if both_resolved:
            return "complete", details
        if any_bad:
            return "incomplete", details
        details["reason"] = "one or both termini too short to test"
        return "untested", details

    # topology_claim is None: see module docstring -- only a clean double
    # resolve is usable without a declared topology.
    if both_resolved:
        details["basis"] = "terminal_evidence"
        details["topology_inferred"] = "linear"
        return "complete", details
    details["reason"] = ("topology unknown and termini not both resolved -- can't distinguish a "
                          "circular replicon (no termini expected) from a truncated/unresolved linear one")
    return "untested", details


def completeness_evidence(sequence_record, terminal_evidence, *, analysis_run_id: str) -> list[EvidenceRecord]:
    """One EvidenceRecord, method="completeness", from `sequence_record`'s
    topology_claim plus its own already-computed terminal EvidenceRecords
    (pass both ends' records; missing ends are read as untested, not absent).
    """
    grade, details = classify_completeness(sequence_record.topology_claim, terminal_evidence)
    return [EvidenceRecord(
        id=new_id("ev"), analysis_run_id=analysis_run_id, sequence_id=sequence_record.id,
        assembly_id=sequence_record.assembly_id or "", contig_id=sequence_record.contig_id or "",
        method="completeness", status=GRADE_TO_STATUS[grade],
        metrics={"grade": grade, **details},
    )]
