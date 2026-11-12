"""GenBank flatfile (GBFF) ingestion: sequence, topology, and feature table in
one self-contained file, so there's no cross-file identifier reconciliation
to do here -- a GBFF record's own sequence IS the thing its features are
coordinates into. (Compare gff3.py, where the annotation and sequence come
from separate files and reconciling their identifiers is the whole problem.)

Biopython already normalizes GenBank's 1-based feature coordinates to
0-based, half-open on parse (SeqFeature.location.start/.end), matching this
package's canonical convention, so no coordinate conversion happens here.
"""
from Bio import SeqIO

from ..models import AnnotationSet, Feature, SequenceRecord, new_id, sequence_hash

_STRAND_BY_BIOPYTHON = {1: "+", -1: "-", None: "."}

# Qualifiers worth keeping on a Feature; everything else in a GenBank record
# (codon_start, transl_table, translation, db_xref, ...) is either derivable
# or not useful at this layer.
_KEPT_QUALIFIERS = ("gene", "locus_tag", "protein_id", "product", "note")


def _attributes(feature) -> dict:
    attrs = {}
    for key in _KEPT_QUALIFIERS:
        values = feature.qualifiers.get(key)
        if values:
            attrs[key] = values[0]
    if "pseudo" in feature.qualifiers or "pseudogene" in feature.qualifiers:
        attrs["pseudo"] = True
    return attrs


def parse_gbff(path, *, assembly_id: str | None = None):
    """Parse every record in a GenBank flatfile.

    Returns a list of (SequenceRecord, AnnotationSet, [Feature, ...]) tuples,
    one per LOCUS in the file (a GBFF commonly holds many, e.g. a whole
    multi-plasmid genome in one file).
    """
    out = []
    for rec in SeqIO.parse(str(path), "genbank"):
        seq = str(rec.seq)
        topology = rec.annotations.get("topology")  # GenBank LOCUS line: "circular" | "linear" | None
        if topology not in ("circular", "linear"):
            topology = None

        sequence_record = SequenceRecord(
            id=sequence_hash(seq), length=len(seq), source="gbff",
            assembly_id=assembly_id, contig_id=rec.id, topology_claim=topology,
        )
        annotation_set = AnnotationSet(
            id=new_id("aset"), sequence_id=sequence_record.id, source="gbff",
            version=rec.annotations.get("sequence_version"),
        )

        # A "gene" feature duplicates its CDS/RNA feature's own span+qualifiers
        # when one exists -- skip it then, but KEEP a standalone "gene" (no
        # CDS at all), since that's exactly how a pseudogene is represented:
        # a frameshifted/truncated locus has no CDS feature, only the gene
        # feature with /pseudo, and that's the one place its presence is
        # recorded at all.
        coding_locus_tags = {
            f.qualifiers["locus_tag"][0]
            for f in rec.features
            if f.type not in ("source", "gene") and f.qualifiers.get("locus_tag")
        }

        features = []
        for f in rec.features:
            if f.type == "source":
                continue
            if f.type == "gene" and f.qualifiers.get("locus_tag", [None])[0] in coding_locus_tags:
                continue
            start, end = int(f.location.start), int(f.location.end)
            strand = _STRAND_BY_BIOPYTHON.get(f.location.strand, ".")
            features.append(Feature(
                id=new_id("feat"), annotation_set_id=annotation_set.id,
                sequence_id=sequence_record.id, feature_type=f.type,
                start=start, end=end, strand=strand, attributes=_attributes(f),
            ))

        out.append((sequence_record, annotation_set, features))
    return out
