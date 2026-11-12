"""Persistent, cross-run JSON store for canonical records.

JSON files are the source of truth. A record is written once per id and
never overwritten -- for SequenceRecord specifically, the id IS a content
hash, so "the same id already exists" means "this is the same sequence",
and save() is correctly a no-op rather than an error. This is what lets a
later run add evidence for a sequence without redoing an earlier run's work.

The SQLite index (index.py) is built from these files and is always
rebuildable; it is never where a record actually lives.
"""
from pathlib import Path

from ..models import (
    AnalysisRun,
    AnnotationSet,
    Classification,
    EvidenceRecord,
    Feature,
    ReferenceRecord,
    SequenceRecord,
)

# entity type name -> (directory name, dataclass)
ENTITY_TYPES = {
    "sequence": ("sequences", SequenceRecord),
    "annotation_set": ("annotation_sets", AnnotationSet),
    "feature": ("features", Feature),
    "reference": ("references", ReferenceRecord),
    "evidence": ("evidence", EvidenceRecord),
    "classification": ("classifications", Classification),
    "analysis_run": ("analysis_runs", AnalysisRun),
}


class EvidenceStore:
    """One directory tree, one subdirectory per entity type, one file per record."""

    def __init__(self, root: Path | str):
        self.root = Path(root)
        for dirname, _ in ENTITY_TYPES.values():
            (self.root / dirname).mkdir(parents=True, exist_ok=True)

    def _path(self, entity_type: str, record_id: str) -> Path:
        dirname, _ = ENTITY_TYPES[entity_type]
        return self.root / dirname / f"{record_id}.json"

    def save(self, entity_type: str, record) -> Path:
        """Write a record if its id isn't already on disk; otherwise leave it.

        Deliberately does not compare content on a repeat id: for
        SequenceRecord the id is a content hash, so a repeat id is always
        the same sequence by construction, and for every other type a
        repeat id would mean the caller reused an id, which is a caller
        bug this store has no business adjudicating.
        """
        path = self._path(entity_type, record.id)
        if not path.is_file():
            path.write_text(record.to_json())
        return path

    def load(self, entity_type: str, record_id: str):
        _, cls = ENTITY_TYPES[entity_type]
        return cls.from_json(self._path(entity_type, record_id).read_text())

    def exists(self, entity_type: str, record_id: str) -> bool:
        return self._path(entity_type, record_id).is_file()

    def list_ids(self, entity_type: str) -> list[str]:
        dirname, _ = ENTITY_TYPES[entity_type]
        return sorted(p.stem for p in (self.root / dirname).glob("*.json"))

    def iter_records(self, entity_type: str):
        for record_id in self.list_ids(entity_type):
            yield self.load(entity_type, record_id)
