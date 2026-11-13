"""Canonical records for sequences, annotations, evidence, and classifications.

See docs/development_plan's Phase 1 for the design rationale. Each record type
here is deliberately a flat, frozen dataclass: evidence acquisition, reference
curation, annotation, and classification resolution stay separable because
nothing here reaches into another stage's logic -- a record only ever
*references* another record by id.

Versioning: `schema_version` on every record is bumped whenever that record
type's fields change shape; store.py keeps old versions readable rather than
migrating files in place.
"""
import dataclasses
import time
from dataclasses import field

from .base import Record

# EvidenceRecord.status: what this one method observed, not a final call.
EVIDENCE_STATUSES = frozenset({"hit", "no_hit", "below_threshold", "method_failure", "untested"})
ANALYSIS_RUN_STATUSES = frozenset({"running", "done", "failed"})
QUALITY_TIERS = frozenset({"A", "B", "C", "D"})
TOPOLOGY_CLAIMS = frozenset({"circular", "linear"})
STRANDS = frozenset({"+", "-", "."})
SOURCE_DBS = frozenset({"wp", "pf32"})


@dataclasses.dataclass(frozen=True)
class SequenceRecord(Record):
    """One sequence's identity: content hash, length, and where it was first seen.

    `id` IS the content hash (sequence_hash() in base.py) -- order/case/
    whitespace independent, not reverse-complement independent (see
    web/jobs.py's genome_hash for the same deliberate choice at the
    whole-genome level). This is what lets the same sequence uploaded in two
    different runs accumulate evidence under one record instead of two
    disconnected ones.
    """
    id: str
    length: int
    source: str  # "fasta" | "gbff" | "legacy_xml"
    assembly_id: str | None = None
    contig_id: str | None = None
    topology_claim: str | None = None  # a claim, not established circularity -- see Phase 3
    created_at: float = field(default_factory=time.time)
    schema_version: int = 1

    def __post_init__(self):
        if len(self.id) != 64 or any(c not in "0123456789abcdef" for c in self.id):
            raise ValueError(f"SequenceRecord.id must be a sha256 hex digest, got {self.id!r}")
        if self.length <= 0:
            raise ValueError(f"SequenceRecord.length must be positive, got {self.length}")
        if not self.source:
            raise ValueError("SequenceRecord.source is required")
        if self.topology_claim is not None and self.topology_claim not in TOPOLOGY_CLAIMS:
            raise ValueError(f"Unknown topology_claim: {self.topology_claim!r}")


@dataclasses.dataclass(frozen=True)
class AnnotationSet(Record):
    """One imported or generated batch of features for a sequence."""
    id: str
    sequence_id: str
    source: str  # "gff3" | "gbff" | "generated"
    version: str | None = None
    created_at: float = field(default_factory=time.time)
    schema_version: int = 1

    def __post_init__(self):
        if not self.id or not self.sequence_id or not self.source:
            raise ValueError("AnnotationSet requires id, sequence_id, and source")


@dataclasses.dataclass(frozen=True)
class Feature(Record):
    """A gene/CDS/pseudogene/repeat/telomere/etc. 0-based, half-open coordinates."""
    id: str
    annotation_set_id: str
    sequence_id: str
    feature_type: str
    start: int
    end: int
    strand: str
    attributes: dict = field(default_factory=dict)  # gene, locus_tag, protein_id, product, ...
    parent_id: str | None = None
    schema_version: int = 1

    def __post_init__(self):
        if self.start < 0 or self.end < self.start:
            raise ValueError(f"Feature coordinates invalid: start={self.start}, end={self.end}")
        if self.strand not in STRANDS:
            raise ValueError(f"Feature.strand must be one of {sorted(STRANDS)}, got {self.strand!r}")
        if not self.feature_type:
            raise ValueError("Feature.feature_type is required")


@dataclasses.dataclass(frozen=True)
class ReferenceRecord(Record):
    """One reference sequence's eligibility/quality/taxonomy for a release."""
    id: str  # accession or hit_id as it appears in the BLAST database
    name: str  # e.g. "lp28-1"
    source_db: str  # "wp" | "pf32"
    strain: str | None = None
    genospecies: str | None = None
    length: int | None = None
    quality_tier: str | None = None  # Phase 3; None until curated
    tier_rationale: str | None = None  # Phase 3 Part C: why this tier, e.g. "both termini resolved"
    release: str | None = None  # reference db version tag, e.g. "v10"
    schema_version: int = 2

    def __post_init__(self):
        if self.source_db not in SOURCE_DBS:
            raise ValueError(f"ReferenceRecord.source_db must be one of {sorted(SOURCE_DBS)}")
        if self.quality_tier is not None and self.quality_tier not in QUALITY_TIERS:
            raise ValueError(f"Unknown quality_tier: {self.quality_tier!r}")
        if not self.id or not self.name:
            raise ValueError("ReferenceRecord requires id and name")


@dataclasses.dataclass(frozen=True)
class EvidenceRecord(Record):
    """One observation from one method against one sequence, within one run.

    `status` is what THIS method observed -- not a final call. Missing
    evidence (untested/method_failure) must never be read as evidence of
    absence; that distinction is why status is its own field rather than
    folding a null hit into "no evidence".
    """
    id: str
    analysis_run_id: str
    sequence_id: str
    assembly_id: str
    contig_id: str
    method: str  # "pf32" | "wp" | "terminal" | "circularization" | "gene_content_blast" |
    # "gene_content_annotation" | "synteny_partition_block_blast" | "synteny_partition_block_annotation" |
    # "completeness"
    status: str
    target_reference_id: str | None = None
    metrics: dict = field(default_factory=dict)
    method_version: str | None = None
    parameters: dict = field(default_factory=dict)
    created_at: float = field(default_factory=time.time)
    schema_version: int = 1

    def __post_init__(self):
        if self.status not in EVIDENCE_STATUSES:
            raise ValueError(f"EvidenceRecord.status must be one of {sorted(EVIDENCE_STATUSES)}")
        if not self.method:
            raise ValueError("EvidenceRecord.method is required")


@dataclasses.dataclass(frozen=True)
class Classification(Record):
    """The resolver's proposed call for one sequence, from one analysis run.

    Identity (major_family/subfamily) and structure (structural_variant) are
    kept as separate fields deliberately -- an `lp28-1` call does not by
    itself establish a complete, unfused linear replicon.
    """
    id: str
    analysis_run_id: str
    sequence_id: str
    assembly_id: str
    contig_id: str
    major_family: str | None
    decision_rule: str
    resolver_version: str
    subfamily: str | None = None
    structural_variant: str | None = None  # "fusion" | "rearrangement" | "mosaic" | "unresolved" | None
    uncertainty: str | None = None  # "ambiguous" | "unclassified" | None
    supporting_evidence_ids: list = field(default_factory=list)
    contradicting_evidence_ids: list = field(default_factory=list)
    created_at: float = field(default_factory=time.time)
    schema_version: int = 1

    def __post_init__(self):
        if not self.decision_rule:
            raise ValueError("Classification.decision_rule is required")
        if not self.resolver_version:
            raise ValueError("Classification.resolver_version is required")


@dataclasses.dataclass(frozen=True)
class AnalysisRun(Record):
    """One CLI invocation / dataset run: versions, parameters, and status.

    Scope is deliberately the whole invocation (potentially many sequences
    under one set of method/database/resolver versions), not one run per
    sequence -- that's what lets "this whole dataset was processed together"
    stay a single, queryable fact.
    """
    id: str
    dataset_label: str
    resolver_version: str
    status: str  # "running" | "done" | "failed"
    method_versions: dict = field(default_factory=dict)
    database_version: str | None = None
    parameters: dict = field(default_factory=dict)
    started_at: float = field(default_factory=time.time)
    finished_at: float | None = None
    schema_version: int = 1

    def __post_init__(self):
        if self.status not in ANALYSIS_RUN_STATUSES:
            raise ValueError(f"AnalysisRun.status must be one of {sorted(ANALYSIS_RUN_STATUSES)}")
        if not self.dataset_label:
            raise ValueError("AnalysisRun.dataset_label is required")
