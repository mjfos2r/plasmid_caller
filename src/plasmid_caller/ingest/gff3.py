"""GFF3 ingestion: coordinate-based annotations for externally-supplied
sequences.

Unlike GBFF, a GFF3 file's own `seqid` column is just a string that's
supposed to match something in a separately-provided FASTA -- and that match
is not guaranteed (different accession conventions, a renamed contig, a GFF3
produced by a different tool than whatever made the FASTA). Per the
development plan: "do not silently attach features to the wrong contig." So
reconciliation here is strict by default -- any GFF3 seqid that doesn't
exactly match a key in the caller-supplied `sequences` mapping fails loudly,
listing every mismatch found at once, rather than being silently dropped or
guessed at.

GFF3 coordinates are 1-based, inclusive (both start and end); this module
converts to this package's canonical 0-based, half-open convention.
"""
import urllib.parse

from ..models import AnnotationSet, Feature, SequenceRecord, new_id, sequence_hash


class SequenceReconciliationError(ValueError):
    """A GFF3 file referenced sequence ids that weren't in the supplied sequences."""

    def __init__(self, unmatched_seqids):
        self.unmatched_seqids = sorted(unmatched_seqids)
        super().__init__(
            f"GFF3 references {len(self.unmatched_seqids)} sequence id(s) not found "
            f"in the supplied sequences: {', '.join(self.unmatched_seqids)}"
        )


def _parse_attributes(raw: str) -> dict:
    attrs = {}
    for part in raw.strip().split(";"):
        if not part or "=" not in part:
            continue
        key, _, value = part.partition("=")
        attrs[urllib.parse.unquote(key)] = urllib.parse.unquote(value)
    return attrs


def parse_gff3(path, sequences: dict, *, assembly_id: str | None = None):
    """Parse a GFF3 file against caller-supplied sequences (seqid -> bases).

    Returns a list of (SequenceRecord, AnnotationSet, [Feature, ...]) tuples,
    one per seqid actually referenced in the GFF3 -- a sequence present in
    `sequences` but never mentioned in the file is simply not included; this
    function only ever reports on what the GFF3 actually annotates.

    Raises SequenceReconciliationError, listing every offending seqid, if the
    GFF3 references any seqid not present in `sequences`.
    """
    rows_by_seqid: dict[str, list[dict]] = {}
    seqids_seen = set()

    with open(path) as handle:
        for line in handle:
            if not line.strip() or line.startswith("#"):
                continue
            fields = line.rstrip("\n").split("\t")
            if len(fields) != 9:
                continue
            seqid, _source, ftype, start, end, _score, strand, _phase, raw_attrs = fields
            seqids_seen.add(seqid)
            rows_by_seqid.setdefault(seqid, []).append({
                "type": ftype,
                "start": int(start),
                "end": int(end),
                "strand": strand if strand in ("+", "-") else ".",
                "attributes": _parse_attributes(raw_attrs),
            })

    unmatched = seqids_seen - set(sequences)
    if unmatched:
        raise SequenceReconciliationError(unmatched)

    out = []
    for seqid, rows in rows_by_seqid.items():
        seq = sequences[seqid]
        sequence_record = SequenceRecord(
            id=sequence_hash(seq), length=len(seq), source="gff3",
            assembly_id=assembly_id, contig_id=seqid,
        )
        annotation_set = AnnotationSet(
            id=new_id("aset"), sequence_id=sequence_record.id, source="gff3",
        )

        # Two passes: first assign every row its own Feature id and record any
        # GFF3 "ID" attribute it declares, then resolve "Parent" references
        # against that map -- a Parent line can appear before or after its
        # child in file order, so parent_id can't be resolved in one pass.
        feature_ids = [new_id("feat") for _ in rows]
        gff_id_to_feature_id = {
            row["attributes"]["ID"]: feature_ids[i]
            for i, row in enumerate(rows) if row["attributes"].get("ID")
        }

        features = []
        for feature_id, row in zip(feature_ids, rows):
            parent_gff_id = row["attributes"].get("Parent")
            parent_id = gff_id_to_feature_id.get(parent_gff_id) if parent_gff_id else None
            features.append(Feature(
                id=feature_id, annotation_set_id=annotation_set.id,
                sequence_id=sequence_record.id, feature_type=row["type"],
                start=row["start"] - 1, end=row["end"], strand=row["strand"],
                attributes=row["attributes"], parent_id=parent_id,
            ))

        out.append((sequence_record, annotation_set, features))
    return out
