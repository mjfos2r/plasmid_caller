from plasmid_caller.models import AnalysisRun, EvidenceRecord, SequenceRecord, new_id, sequence_hash
from plasmid_caller.store import EvidenceStore, index


def make_sequence(seq="ACGTACGT", **overrides):
    defaults = dict(id=sequence_hash(seq), length=len(seq), source="fasta",
                     assembly_id="asm1", contig_id="contig_1")
    defaults.update(overrides)
    return SequenceRecord(**defaults)


def test_save_and_load_round_trips(tmp_path):
    store = EvidenceStore(tmp_path)
    seq = make_sequence()
    store.save("sequence", seq)
    assert store.exists("sequence", seq.id)
    assert store.load("sequence", seq.id) == seq


def test_save_is_idempotent_on_repeat_content_addressed_id(tmp_path):
    """Two runs seeing the same sequence both try to save it; the second is a no-op, not an error."""
    store = EvidenceStore(tmp_path)
    first = make_sequence(assembly_id="asm1", contig_id="contig_1")
    store.save("sequence", first)

    second = make_sequence(assembly_id="asm2", contig_id="contig_9")  # same hash, different provenance
    assert second.id == first.id
    store.save("sequence", second)  # must not raise

    # The first writer's provenance wins; nothing is overwritten.
    assert store.load("sequence", first.id) == first


def test_list_ids_and_iter_records(tmp_path):
    store = EvidenceStore(tmp_path)
    a = make_sequence("ACGTACGT")
    b = make_sequence("TTTTTTTT")
    store.save("sequence", a)
    store.save("sequence", b)
    assert store.list_ids("sequence") == sorted([a.id, b.id])
    assert {r.id for r in store.iter_records("sequence")} == {a.id, b.id}


def test_cross_run_accumulation_without_rerunning_anything(tmp_path):
    """The scenario the whole store exists for: run 2 adds evidence for a
    sequence run 1 already saw, without touching run 1's records."""
    store = EvidenceStore(tmp_path)
    seq = make_sequence()
    store.save("sequence", seq)

    run1 = AnalysisRun(id=new_id("run"), dataset_label="batch1", resolver_version="v1", status="done")
    run2 = AnalysisRun(id=new_id("run"), dataset_label="batch2", resolver_version="v1", status="done")
    store.save("analysis_run", run1)
    store.save("analysis_run", run2)

    ev1 = EvidenceRecord(id=new_id("ev"), analysis_run_id=run1.id, sequence_id=seq.id,
                          assembly_id="asm1", contig_id="contig_1", method="pf32", status="hit")
    ev2 = EvidenceRecord(id=new_id("ev"), analysis_run_id=run2.id, sequence_id=seq.id,
                          assembly_id="asm2", contig_id="contig_9", method="synteny", status="hit")
    store.save("evidence", ev1)
    store.save("evidence", ev2)

    all_evidence_for_seq = [e for e in store.iter_records("evidence") if e.sequence_id == seq.id]
    assert {e.method for e in all_evidence_for_seq} == {"pf32", "synteny"}
    # run1's evidence is untouched by run2's write.
    assert store.load("evidence", ev1.id) == ev1


def test_index_rebuild_is_queryable_and_disposable(tmp_path):
    store = EvidenceStore(tmp_path / "store")
    seq = make_sequence()
    store.save("sequence", seq)
    run = AnalysisRun(id=new_id("run"), dataset_label="batch1", resolver_version="v1", status="done")
    store.save("analysis_run", run)
    ev = EvidenceRecord(id=new_id("ev"), analysis_run_id=run.id, sequence_id=seq.id,
                         assembly_id="asm1", contig_id="contig_1", method="wp", status="hit",
                         metrics={"overall_percent_identity": 99.1})
    store.save("evidence", ev)

    db_path = tmp_path / "index.sqlite3"
    index.rebuild(store, db_path)

    conn = index.connect(db_path)
    rows = conn.execute("SELECT * FROM evidence WHERE sequence_id = ?", (seq.id,)).fetchall()
    assert len(rows) == 1
    assert rows[0]["method"] == "wp"
    conn.close()

    # Disposable: delete it, rebuild from the JSON files alone, same result.
    db_path.unlink()
    index.rebuild(store, db_path)
    conn = index.connect(db_path)
    assert conn.execute("SELECT COUNT(*) FROM evidence").fetchone()[0] == 1
    conn.close()
