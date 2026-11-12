"""Rebuildable SQLite query index over an EvidenceStore's JSON files.

Never the source of truth -- delete the database file and rebuild()
recreates it from the JSON records. Mirrors the GenomeIndex pattern already
used by the (shelved) web viewer, applied to the richer Phase 1 record set.
Each table carries the columns a query is actually likely to filter on,
plus the full record as JSON in `data` for everything else.
"""
import sqlite3
from pathlib import Path

# entity type -> (table name, indexed columns, including "id")
INDEX_SPEC = {
    "sequence": ("sequences", ["id", "assembly_id", "contig_id", "length", "source"]),
    "annotation_set": ("annotation_sets", ["id", "sequence_id", "source"]),
    "feature": ("features", ["id", "annotation_set_id", "sequence_id", "feature_type", "start", "end"]),
    "reference": ("reference_records", ["id", "name", "source_db", "quality_tier"]),
    "evidence": ("evidence", ["id", "analysis_run_id", "sequence_id", "assembly_id", "contig_id", "method", "status"]),
    "classification": ("classifications",
                        ["id", "analysis_run_id", "sequence_id", "assembly_id", "contig_id", "major_family"]),
    "analysis_run": ("analysis_runs", ["id", "dataset_label", "status"]),
}

_INTEGER_COLUMNS = {"length", "start", "end"}


def connect(db_path: Path | str) -> sqlite3.Connection:
    conn = sqlite3.connect(db_path)
    conn.row_factory = sqlite3.Row
    return conn


def rebuild(store, db_path: Path | str) -> None:
    """Recreate the index at db_path from every record currently in `store`."""
    db_path = Path(db_path)
    if db_path.exists():
        db_path.unlink()

    conn = sqlite3.connect(db_path)
    try:
        for entity_type, (table, columns) in INDEX_SPEC.items():
            col_defs = ", ".join(
                f'"{c}" {"INTEGER" if c in _INTEGER_COLUMNS else "TEXT"}' for c in columns
            )
            conn.execute(f'CREATE TABLE "{table}" ({col_defs}, data TEXT NOT NULL, PRIMARY KEY ("id"))')

            rows = []
            for record in store.iter_records(entity_type):
                values = record.to_dict()
                rows.append((*(values.get(c) for c in columns), record.to_json()))

            if rows:
                placeholders = ", ".join(["?"] * (len(columns) + 1))
                conn.executemany(f'INSERT INTO "{table}" VALUES ({placeholders})', rows)
        conn.commit()
    finally:
        conn.close()
