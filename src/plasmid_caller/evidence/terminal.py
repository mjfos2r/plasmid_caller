"""Terminal/topology evidence: does an end of a sequence carry a resolved
Borrelia hairpin telomere?

Biology, from Tourand, Deneke, Moriarty & Chaconas, "Characterization and in
vitro reaction properties of 19 unique hairpin telomeres from the linear
plasmids of the lyme disease spirochete", J. Biol. Chem. 284(11):7264-7272
(2009) -- the primary source for every position/sequence below:

- Position 1 is the terminal nucleotide itself (the hairpin tip).
- Box 3, the 8 nt sequence TTAGTATA, sits at the INVARIANT position 14-21
  across all three telomere types -- this is the sequence-specific ResT
  recognition/cleavage element (box 3-5 region), confirmed functionally: a
  single nucleotide insertion or deletion at the axis of symmetry (just
  left of box 1) measurably killed or crippled in vitro resolution. It was
  exact in 16 of 19 real B31 telomeres, with a single mismatch in the other 3.
- Box 1 varies by telomere type and is NOT required for a real telomere:
  Type 1 carries the original box 1 (TATAAT) at positions 2-7; Type 2
  carries a modified box 1 (TATTAT) at positions 5-10; Type 3 has neither,
  but still has box 3 at the same invariant position.

So the real signal is a fixed-position, (near-)fixed-sequence motif, not a
palindrome -- an earlier version of this module scanned for terminal
self-complementarity instead, which was the wrong shape for the actual
mechanism, and has been replaced.

Evidence generators report observations, not final calls (see the
development plan): finding box 3 exactly where expected is strong evidence
this end is a resolved telomere ("resolved"); finding it elsewhere nearby
but not at the expected position means the telomere sequence survived into
the assembly but this contig doesn't actually terminate there -- an
unresolved apex, a truncated contig, or a fusion/concatenation artifact
("internal"), which is a distinct, actionable finding, not a weaker "hit";
a sequence too short to even test the expected position is "truncated";
and a long-enough sequence with no match anywhere in the search window is
"absent" -- genuinely no evidence either way, never proof of incompleteness.
"""
from ..models import EvidenceRecord, new_id

BOX3 = "TTAGTATA"
BOX3_START_1INDEXED = 14  # position of box3's first base, counting the terminal nucleotide as 1
BOX3_MAX_MISMATCHES = 1  # observed in 3 of 19 real B31 telomeres (Tourand et al. 2009)

# The "elsewhere" fallback search (below) deliberately does NOT reuse
# BOX3_MAX_MISMATCHES: that 1-mismatch tolerance is only trustworthy over the
# narrow ~11-position "at_position" neighborhood (BOX3_POSITION_TOLERANCE)
# it was justified against. Applying it to every position across the whole
# ~1000bp search window turns an 8bp motif into one with enough slack to
# appear by pure chance: simulated against 2000 random 1000bp sequences with
# zero biology in them, that combination graded 31.6% of them "internal" and
# even 0.2% "resolved" -- a huge false-positive rate that was silently
# inflating every "partial"/"incomplete" call built on top of this module
# (surfaced by the Phase 3 reference-pool survey, see
# references/completeness_survey.py). Requiring an exact match for
# "elsewhere" specifically drops that same simulation's false-positive rate
# to 1.4%, while leaving the paper-justified at-position tolerance untouched.
BOX3_ELSEWHERE_MAX_MISMATCHES = 0

# Tourand et al.'s own isolated, purpose-sequenced telomere reads land box3 at
# EXACTLY position 14 every time (0 variance across all 19) -- but a real
# whole-genome assembly can call the literal terminal base a couple of bp
# differently than that dedicated approach did (even Tourand et al. flag this
# kind of ambiguity themselves: non-templated residues and mixed reads right
# at the terminus). A real example: the bundled B31 reference assembly's own
# lp54 contig places an exact (0-mismatch) box3 match at position 12, not 14.
# Treating that as "internal" (present, but not the terminus) would be wrong
# -- it's a boundary-calling difference, not a structural problem -- so
# "at_position" accepts a small window around the expected start rather than
# requiring an exact match.
BOX3_POSITION_TOLERANCE = 5

BOX1_ORIGINAL = "TATAAT"      # Type 1, positions 2-7
BOX1_MODIFIED = "TATTAT"      # Type 2, positions 5-10

_COMPLEMENT = str.maketrans("ACGTNacgtn", "TGCANtgcan")


def reverse_complement(sequence: str) -> str:
    return sequence.translate(_COMPLEMENT)[::-1]

DEFAULT_SEARCH_WINDOW = 1000  # bp from each terminus searched for an "internal" (mis-sited) box 3

GRADE_TO_STATUS = {
    "resolved": "hit",
    "internal": "below_threshold",
    "truncated": "untested",
    "absent": "no_hit",
}


def _oriented_window(sequence: str, end: str, length: int) -> str:
    """`length` bases from `end`, with index 0 = the terminal nucleotide itself.

    A whole contig is one continuous top-strand coordinate system; past a
    hairpin at the right end, the molecule folds back and continues as the
    complementary strand heading back toward the start, so recovering "read
    inward from this terminus" at the 3' end needs the reverse COMPLEMENT of
    the tail, not just its reverse. (The isolated single-telomere GenBank
    deposits like FJ472325-FJ472342 are each already reported in that end's
    own local 5'->3' frame -- for a right end, that's the complementary
    strand already -- so plain reversal happens to validate against them;
    that does not carry over to slicing a real whole-genome FASTA's tail.)
    """
    if end == "3p":
        return reverse_complement(sequence[-length:])
    if end == "5p":
        return sequence[:length]
    raise ValueError(f"end must be '5p' or '3p', got {end!r}")


def _mismatches(a: str, b: str) -> int:
    return sum(1 for x, y in zip(a, b) if x != y)


def _find_box3(window: str) -> tuple[str | None, int | None, int | None]:
    """("at_position"|"elsewhere"|None, 0-indexed position, mismatches)."""
    expected_start = BOX3_START_1INDEXED - 1
    near_positions = range(max(0, expected_start - BOX3_POSITION_TOLERANCE),
                            expected_start + BOX3_POSITION_TOLERANCE + 1)

    best_at_position = None
    for i in near_positions:
        candidate = window[i:i + len(BOX3)].upper()
        if len(candidate) != len(BOX3):
            continue
        mm = _mismatches(candidate, BOX3)
        if mm <= BOX3_MAX_MISMATCHES and (best_at_position is None or mm < best_at_position[2]):
            best_at_position = ("at_position", i, mm)
    if best_at_position:
        return best_at_position

    best_elsewhere = None
    for i in range(len(window) - len(BOX3) + 1):
        if i in near_positions:
            continue
        candidate = window[i:i + len(BOX3)].upper()
        mm = _mismatches(candidate, BOX3)
        if mm <= BOX3_ELSEWHERE_MAX_MISMATCHES and (best_elsewhere is None or mm < best_elsewhere[2]):
            best_elsewhere = ("elsewhere", i, mm)
    return best_elsewhere or (None, None, None)


def _classify_box1(window: str) -> int:
    """1 (original box 1), 2 (modified box 1), or 3 (neither) -- only meaningful
    once box 3 has already been found at its expected position."""
    if window[1:7].upper() == BOX1_ORIGINAL:
        return 1
    if window[4:10].upper() == BOX1_MODIFIED:
        return 2
    return 3


def grade_terminus(sequence: str, end: str, *,
                    search_window: int = DEFAULT_SEARCH_WINDOW) -> tuple[str, dict]:
    """Grade one end of `sequence`: ("resolved"|"internal"|"truncated"|"absent", details)."""
    window = _oriented_window(sequence, end, min(len(sequence), search_window))
    min_length_to_test = BOX3_START_1INDEXED - 1 + len(BOX3)

    if len(window) < min_length_to_test:
        return "truncated", {"window_length": len(window)}

    kind, position, mismatches = _find_box3(window)
    details = {"window_length": len(window)}

    if kind == "at_position":
        details["box3_position"] = position + 1  # report 1-indexed, matching the paper
        details["box3_mismatches"] = mismatches
        details["telomere_type"] = _classify_box1(window)
        return "resolved", details

    if kind == "elsewhere":
        details["box3_position"] = position + 1
        details["box3_mismatches"] = mismatches
        return "internal", details

    return "absent", details


def terminal_evidence(sequence_record, sequence: str, *, analysis_run_id: str,
                       **grade_kwargs) -> list[EvidenceRecord]:
    """One EvidenceRecord per end of `sequence_record`, method="terminal"."""
    records = []
    for end in ("5p", "3p"):
        grade, details = grade_terminus(sequence, end, **grade_kwargs)
        records.append(EvidenceRecord(
            id=new_id("ev"),
            analysis_run_id=analysis_run_id,
            sequence_id=sequence_record.id,
            assembly_id=sequence_record.assembly_id or "",
            contig_id=sequence_record.contig_id or "",
            method="terminal",
            status=GRADE_TO_STATUS[grade],
            metrics={"end": end, "grade": grade, **details},
        ))
    return records
