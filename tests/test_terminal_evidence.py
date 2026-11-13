"""Regression tests for terminal/topology evidence, grounded in real telomere
sequences from Tourand, Deneke, Moriarty & Chaconas, J. Biol. Chem.
284(11):7264-7272 (2009), GenBank accessions FJ472325-FJ472342.

These are isolated single-telomere deposits: GenBank itself writes both
"left end" and "right end" telomere reads starting at the terminal
nucleotide (position 1), so they're graded with end="5p" regardless of
their L/R label -- that label is about which end of the plasmid it is
biologically, not which end of the deposited string the terminus sits at.
A real whole contig's 3' tail is a different shape (the terminus is the
LAST character of a long sequence), covered separately below.
"""
import random

import pytest

from plasmid_caller.evidence.terminal import grade_terminus, reverse_complement, terminal_evidence
from plasmid_caller.models import SequenceRecord, sequence_hash

# Real sequences, fetched directly from NCBI efetch (not retyped).
LP56_L = "AATTTATTATCTTTTAGTATAATGCACTAAAA"       # FJ472325, 32 bp
LP21_L = "ATATAATTTTTTATTAGTATAGAGTATTTTG"        # FJ472341, 31 bp
LP21_R = "AAATTAGTTTTTTTTAGTATAAAGC"              # FJ472342.2, 25 bp
LP25_L = "TATAAATTTTTAAATAGTATAGTTATTTTAGCTCTAAAGATTAACTCAAATAACTTAACGTGTAAATCA"  # FJ472339, 69 bp
LP38_L = "AATTTACAATTTTTTA"                       # FJ472328, 16 bp -- genuinely truncated deposit
LP54_R = "TAATAAGAGTTTATTAGTATACTAATAAACTCTTATTAAAAGGCATTTTAT"  # FJ472327, 51 bp


@pytest.mark.parametrize("name, seq, telomere_type, mismatches", [
    ("lp56_L", LP56_L, 2, 0),
    ("lp21_L", LP21_L, 1, 0),
    ("lp21_R", LP21_R, 3, 0),
    ("lp54_R", LP54_R, 3, 0),
])
def test_real_telomeres_grade_as_resolved_at_the_exact_literature_position(
    name, seq, telomere_type, mismatches,
):
    grade, details = grade_terminus(seq, "5p")
    assert grade == "resolved"
    assert details["box3_position"] == 14  # positions 14-21, per the paper
    assert details["box3_mismatches"] == mismatches
    assert details["telomere_type"] == telomere_type


def test_real_telomere_with_the_papers_documented_single_mismatch():
    """lp25_L is one of the 3/19 real telomeres with a single bp mismatch in box 3."""
    grade, details = grade_terminus(LP25_L, "5p")
    assert grade == "resolved"
    assert details["box3_mismatches"] == 1
    assert details["telomere_type"] == 3  # no box 1 in this one


def test_real_but_genuinely_truncated_deposit():
    """lp38_L is only 16 bp -- too short to reach box 3's expected position (14-21)."""
    grade, details = grade_terminus(LP38_L, "5p")
    assert grade == "truncated"
    assert details == {"window_length": 16}


def test_3p_end_of_a_real_whole_contig_recovers_the_same_telomere():
    """A real contig's 3' tail: interior sequence, then the telomere reverse-
    complemented so its own terminal nucleotide lands on the contig's actual
    last base (past a hairpin, the molecule continues as the complementary
    strand, not just the same strand read backwards)."""
    interior = "".join(random.Random(7).choices("ACGT", k=200))
    contig = interior + reverse_complement(LP56_L)
    grade, details = grade_terminus(contig, "3p")
    assert grade == "resolved"
    assert details["box3_position"] == 14
    assert details["telomere_type"] == 2


def test_box3_present_but_not_at_the_expected_position_grades_internal():
    """The telomere motif survived into the assembly, but this contig doesn't
    actually terminate there -- an unresolved apex or truncated/fused contig."""
    interior_before = "".join(random.Random(8).choices("ACGT", k=50))
    interior_after = "".join(random.Random(9).choices("ACGT", k=50))
    # box3 sitting well past the expected 14-21 window, with unrelated bases in front of it
    misplaced = interior_before + "TTAGTATA" + interior_after
    grade, details = grade_terminus(misplaced, "5p")
    assert grade == "internal"
    assert details["box3_mismatches"] == 0
    assert details["box3_position"] == len(interior_before) + 1


def test_no_box3_anywhere_grades_absent():
    sequence = "".join(random.Random(10).choices("ACGT", k=500))
    grade, details = grade_terminus(sequence, "5p")
    assert grade == "absent"
    assert details == {"window_length": 500}


def test_a_1_mismatch_elsewhere_hit_grades_absent_not_internal():
    """The "elsewhere" fallback must require an EXACT match, not reuse
    box3's 1-mismatch tolerance: simulated against 2000 random 1000bp
    sequences, allowing 1 mismatch anywhere in the window graded 31.6% of
    them "internal" by pure chance (see BOX3_ELSEWHERE_MAX_MISMATCHES's own
    comment) -- a false-positive rate the Phase 3 reference-pool survey
    actually hit in practice. A 1-mismatch-only variant of box3, with no
    exact match anywhere, must NOT be graded "internal"."""
    interior_before = "".join(random.Random(8).choices("ACGT", k=50))
    interior_after = "".join(random.Random(9).choices("ACGT", k=50))
    one_mismatch_box3 = "TTAGTATC"  # last base changed: TTAGTATA -> TTAGTATC
    misplaced = interior_before + one_mismatch_box3 + interior_after
    grade, details = grade_terminus(misplaced, "5p")
    assert grade == "absent"


def test_an_exact_elsewhere_hit_still_grades_internal():
    """The exact-match tightening must not break real detection of a
    correctly-placed-but-mis-sited box3 (the actual signal this grade
    exists for)."""
    interior_before = "".join(random.Random(8).choices("ACGT", k=50))
    interior_after = "".join(random.Random(9).choices("ACGT", k=50))
    misplaced = interior_before + "TTAGTATA" + interior_after
    grade, details = grade_terminus(misplaced, "5p")
    assert grade == "internal"
    assert details["box3_mismatches"] == 0


def test_sequence_too_short_to_test_grades_truncated_not_absent():
    grade, details = grade_terminus("ACGTACGTACGTACGT", "5p")  # 16 bp, needs 21
    assert grade == "truncated"


def test_grade_terminus_rejects_an_unknown_end_argument():
    with pytest.raises(ValueError):
        grade_terminus(LP56_L, "middle")


def test_terminal_evidence_produces_one_graded_record_per_end():
    seq = "".join(random.Random(11).choices("ACGT", k=200)) + reverse_complement(LP56_L)
    record = SequenceRecord(id=sequence_hash(seq), length=len(seq), source="fasta",
                             assembly_id="asm1", contig_id="contig_1")
    evidence = terminal_evidence(record, seq, analysis_run_id="run1")

    assert {e.metrics["end"] for e in evidence} == {"5p", "3p"}
    assert all(e.method == "terminal" for e in evidence)
    assert all(e.sequence_id == record.id for e in evidence)

    by_end = {e.metrics["end"]: e for e in evidence}
    assert by_end["3p"].status == "hit"
    assert by_end["3p"].metrics["grade"] == "resolved"
    assert by_end["5p"].status == "no_hit"
    assert by_end["5p"].metrics["grade"] == "absent"

    for e in evidence:
        assert type(e).from_json(e.to_json()) == e
