"""Convert the existing PF32/WP pipeline's per-contig output into canonical records.

This is a read-only translation layer: it calls scoring.decide_call() and the
same validity checks (_valid_pf32/_valid_wp) the pipeline already uses,
unchanged, rather than reinterpreting them. Phase 1's job is parity, not a
scientific change -- that's guardrail #6 in the development plan. In
particular, this does NOT try to split a legacy call like "lp28-1" into a
major family ("lp28") and a subfamily ("1"); that reinterpretation belongs to
later phases (nomenclature work in Phase 3, the resolver refactor in Phase 5),
so `subfamily` and `structural_variant` are always left unset here.
"""
import pandas

from ..models import Classification, EvidenceRecord, SequenceRecord, new_id, sequence_hash
from ..scoring import _parse_intervals, _valid_pf32, _valid_wp, decide_call

RESOLVER_VERSION = "legacy-decide_call-v1"

METHOD_METRIC_FIELDS = {
    "pf32": ("query_covered_length", "overall_percent_identity", "ref_covered_length",
             "query_intervals", "strain", "genospecies"),
    "wp": ("query_covered_length", "query_coverage_percent", "overall_percent_identity",
           "ref_covered_length", "query_intervals", "strain", "genospecies"),
}

# plasmid_name_{method} is the pipeline's own already-resolved family/subfamily
# label (e.g. "lp28-1") for this method's best hit -- kept in metrics so a
# resolver can read a method's call straight off its EvidenceRecord, without
# re-deriving it from target_reference_id against a separately-versioned
# reference pool (which plan guardrail #7 -- recomputation should stay
# selective -- argues against: the resolver should "reinterpret stored
# evidence", not repeat a lookup that could have since changed).
NAME_FIELD = "plasmid_name"


def _native(value):
    """NaN/pandas.NA -> None; a numpy scalar -> its native Python type; else unchanged."""
    if value is None:
        return None
    try:
        if pandas.isna(value):
            return None
    except (TypeError, ValueError):
        pass
    return value.item() if hasattr(value, "item") else value


def _native_intervals(raw):
    """A TSV-stringified repr, an in-memory list of tuples, or NaN -- always a JSON-safe list."""
    if isinstance(raw, str):
        return [list(interval) for interval in _parse_intervals(raw)]
    if isinstance(raw, (list, tuple)):
        return [list(interval) for interval in raw]
    return []


def _evidence_for_method(row, method, *, analysis_run_id, sequence_id, assembly_id, contig_id):
    name = row.get(f"plasmid_name_{method}")
    if pandas.isna(name):
        status = "no_hit"
    else:
        valid = _valid_pf32(row) if method == "pf32" else _valid_wp(row)
        status = "hit" if valid else "below_threshold"

    metrics = {NAME_FIELD: _native(name)}
    for field in METHOD_METRIC_FIELDS[method]:
        raw = row.get(f"{field}_{method}")
        metrics[field] = _native_intervals(raw) if field == "query_intervals" else _native(raw)
    if method == "pf32":
        metrics["multiple_loci"] = bool(row.get("multiple_loci_pf32", False))
        metrics["concat_call"] = _native(row.get("concat_call_pf32"))

    target_reference_id = _native(row.get(f"plasmid_id_{method}"))

    return EvidenceRecord(
        id=new_id("ev"),
        analysis_run_id=analysis_run_id,
        sequence_id=sequence_id,
        assembly_id=assembly_id,
        contig_id=contig_id,
        method=method,
        status=status,
        target_reference_id=None if target_reference_id is None else str(target_reference_id),
        metrics=metrics,
    )


def adapt_contig(row, *, analysis_run_id, sequence=None):
    """Build (SequenceRecord, [EvidenceRecord, EvidenceRecord], Classification) for one contig.

    `row` is one row of the merged pf32_/wp_ summary table main.py builds
    (a pandas Series, or a plain dict with the same keys) -- the same row
    scoring.decide_call() already consumes. `sequence` is that contig's own
    bases when available (gives the SequenceRecord a real content hash);
    pass None for a --skip_blast run with no FASTA, in which case the id is
    derived from assembly_id:contig_id instead and `source` records that
    this is not a true content hash.
    """
    assembly_id = str(row["assembly_id"])
    contig_id = str(row["contig_id"])
    contig_len = int(row["contig_len"])

    if sequence is not None:
        seq_id = sequence_hash(sequence)
        source = "fasta"
    else:
        seq_id = sequence_hash(f"{assembly_id}:{contig_id}")
        source = "legacy_xml"

    sequence_record = SequenceRecord(
        id=seq_id, length=contig_len, source=source,
        assembly_id=assembly_id, contig_id=contig_id,
    )

    evidence = [
        _evidence_for_method(row, method, analysis_run_id=analysis_run_id, sequence_id=seq_id,
                              assembly_id=assembly_id, contig_id=contig_id)
        for method in ("pf32", "wp")
    ]

    call, rule = decide_call(row)
    unclassified = call == "unclassified"

    classification = Classification(
        id=new_id("cls"),
        analysis_run_id=analysis_run_id,
        sequence_id=seq_id,
        assembly_id=assembly_id,
        contig_id=contig_id,
        major_family=None if unclassified else call,
        decision_rule=rule,
        resolver_version=RESOLVER_VERSION,
        uncertainty="unclassified" if unclassified else None,
        supporting_evidence_ids=[e.id for e in evidence if e.status == "hit"],
    )

    return sequence_record, evidence, classification
