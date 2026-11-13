"""Phase 3 Part B: assess completeness/topology for the live WP reference
pool, reusing Phase 4's terminal_evidence unchanged -- a reference is just a
SequenceRecord like any other, so nothing new needed there.

Deliberately NOT reusing Phase 4's query-time completeness_evidence() here:
that module trusts topology_claim="circular" outright as a scope decision
for query-time classification, where no better signal exists. Reusing that
shortcut to curate the reference pool itself would launder a weak signal
into looking like real curation evidence -- exactly what circularization.py
already empirically ruled out (a start-vs-end overlap scan across the whole
1161-reference WP pool found no signal distinguishing genuinely circular
references from linear/chromosome ones; see that module's own docstring).
So here, every circular-named WP reference is honestly "unresolved" for
completeness: no FASTA-only check exists that says anything else, for any
reference, full stop. Linear-named references (lp*, chromosome -- Borrelia's
own chromosome is itself linear, the whole reason box3 telomeres exist) get
a real signal from terminal_evidence, mapped onto the plan's own Phase 3
Part B vocabulary: "supported_complete" / "likely_complete" / "partial" /
"unresolved".
"""
from ..blast_manager import BlastManager
from ..evidence.terminal import terminal_evidence
from ..models import SequenceRecord, sequence_hash
from .inventory import DEFAULT_WP_DATABASE

COMPLETENESS_LEVELS = frozenset({"supported_complete", "likely_complete", "partial", "unresolved"})


def topology_claim_for_wp_name(name: str) -> str:
    """Borrelia's own naming convention IS its topology: "lp" = linear
    plasmid, "cp" = circular plasmid, and the chromosome itself is linear.
    A compound ambiguous call like "cp32-1+5" still shares one unambiguous
    topology across every option in the ambiguity, since all are
    cp-prefixed -- the ambiguity is about which cp32 paralog, never about
    circularity.
    """
    if name == "chromosome" or name.startswith("lp"):
        return "linear"
    if name.startswith("cp"):
        return "circular"
    raise ValueError(f"Unrecognized WP plasmid family naming convention: {name!r}")


def wp_reference_sequences(database=DEFAULT_WP_DATABASE, blast_manager=None) -> dict[str, str]:
    """accession -> full nucleotide sequence, read directly from the live WP
    BLAST db -- there is no plain multi-FASTA of the current 1161-reference
    pool checked into the repo, only this db."""
    blast_manager = blast_manager or BlastManager()
    result = blast_manager.run_blast_command("blastdbcmd", db=str(database), entry="all", outfmt="%f")
    sequences, accession, chunks = {}, None, []
    for line in result.stdout.splitlines():
        if line.startswith(">"):
            if accession is not None:
                sequences[accession] = "".join(chunks)
            accession, chunks = line[1:].split()[0], []
        else:
            chunks.append(line.strip())
    if accession is not None:
        sequences[accession] = "".join(chunks)
    return sequences


def _completeness_level(end_grades: dict) -> str:
    """"internal" (the telomere motif IS there, just mis-sited -- a real
    rearrangement/fusion signal) is treated as a confirmed defect ("partial")
    regardless of the other end. "absent" is NOT: one end cleanly resolved
    plus the other genuinely absent is NOT given the same "partial" grade as
    two broken ends -- an earlier version of this function lumped them
    together, and that conflation was confirmed, empirically, to be the
    single dominant cause of the reduced WP reference set's real-genome
    classification errors (see representation.py's own docstring and the
    commit introducing this fix): a held-out test against 3 genuinely novel
    genospecies found that the TRUE best-matching strain for every single
    newly-introduced misclassification was excluded for exactly this
    pattern -- a real, well-assembled reference (the B31 lp28-1/lp56 case
    found earlier turned out not to be a one-off). One exact, 0-mismatch
    box3 match is already strong positive evidence the molecule is a
    genuine resolved linear replicon; the other end's "absent" is at least
    as plausible as a telomere variant beyond BOX3_MAX_MISMATCHES's 1-
    mismatch tolerance (itself fit to only 19 literature telomeres) as it
    is a real truncation, so it's graded the same as "untested", not as a
    confirmed problem.
    """
    grades = (end_grades.get("5p"), end_grades.get("3p"))
    resolved_count = sum(1 for g in grades if g == "resolved")
    if resolved_count == 2:
        return "supported_complete"
    if "internal" in grades:
        return "partial"
    if resolved_count == 1:
        return "likely_complete"
    if "absent" in grades:
        return "partial"
    return "unresolved"


def assess_reference_completeness(reference_records, sequences, *, analysis_run_id: str) -> dict:
    """accession -> {"topology", "level", "terminal_evidence": [...]} for
    every given WP ReferenceRecord whose sequence is available in
    `sequences`. Circular references are always "unresolved" (see module
    docstring); linear ones get a real level from terminal_evidence.
    """
    results = {}
    for ref in reference_records:
        seq = sequences.get(ref.id)
        if seq is None:
            continue
        topology = topology_claim_for_wp_name(ref.name)
        if topology == "circular":
            results[ref.id] = {"topology": topology, "level": "unresolved", "terminal_evidence": []}
            continue

        sequence_record = SequenceRecord(id=sequence_hash(seq), length=len(seq), source="wp_reference_db",
                                          contig_id=ref.id, topology_claim=topology)
        terminal_ev = terminal_evidence(sequence_record, seq, analysis_run_id=analysis_run_id)
        end_grades = {e.metrics["end"]: e.metrics["grade"] for e in terminal_ev}
        results[ref.id] = {
            "topology": topology,
            "level": _completeness_level(end_grades),
            "terminal_evidence": terminal_ev,
        }
    return results
