"""Parity test for Phase 1's legacy adapter: a real pipeline run against the
bundled test genome, adapted into canonical records, must agree with what
the pipeline itself wrote out -- the adapter must not change any call.
"""
import logging
import sys
from pathlib import Path

import pandas as pd
import pytest

from plasmid_caller import main as pc
from plasmid_caller.evidence import RESOLVER_VERSION, adapt_contig
from plasmid_caller.models import AnalysisRun, new_id

TEST_DATA = Path(__file__).resolve().parents[1] / "src" / "plasmid_caller" / "test_data"
TEST_FASTA = TEST_DATA / "GCF_000008685.2_ASM868v2_genomic.fna"


@pytest.fixture(scope="module")
def baseline_summary(tmp_path_factory):
    """Run the real CLI once against the bundled genome; return summary_all_calls.tsv.

    main() calls configure_logging(), which reconfigures the "plasmid_caller"
    logger process-wide (handlers, propagate). That's correct for a real CLI
    run but must not leak into other test modules' caplog-based assertions,
    so the logger's state is saved and restored around the call.
    """
    output_dir = tmp_path_factory.mktemp("adapter_parity")
    argv = [
        "plasmid_caller",
        "-i", str(TEST_FASTA),
        "-o", str(output_dir),
        "-t", "2",
        "--quiet",
    ]
    logger = logging.getLogger("plasmid_caller")
    saved_handlers, saved_propagate, saved_level = list(logger.handlers), logger.propagate, logger.level
    old_argv = sys.argv
    sys.argv = argv
    try:
        assert pc.main() == 0
    finally:
        sys.argv = old_argv
        logger.handlers = saved_handlers
        logger.propagate = saved_propagate
        logger.level = saved_level

    file_id = pc.get_file_id(TEST_FASTA)
    return pd.read_csv(output_dir / "summary_all_calls.tsv", sep="\t"), file_id


def test_adapter_agrees_with_the_pipelines_own_final_call(baseline_summary):
    summary_df, _ = baseline_summary
    assert len(summary_df) > 0  # the fixture genome must actually have contigs

    run = AnalysisRun(id=new_id("run"), dataset_label="parity-test", resolver_version=RESOLVER_VERSION,
                       status="done")

    for _, row in summary_df.iterrows():
        sequence_record, evidence, classification = adapt_contig(row, analysis_run_id=run.id)

        expected_call = row["final_call"]
        if expected_call == "unclassified":
            assert classification.major_family is None
            assert classification.uncertainty == "unclassified"
        else:
            assert classification.major_family == expected_call
            assert classification.uncertainty is None

        # Every record must be independently valid and JSON round-trippable --
        # exercises the real row shapes read back from a TSV (stringified
        # intervals, NaN-as-float), not just hand-built synthetic rows.
        assert sequence_record.length == int(row["contig_len"])
        for record in [sequence_record, classification, *evidence]:
            assert type(record).from_json(record.to_json()) == record


def test_evidence_status_matches_whether_each_method_actually_passed(baseline_summary):
    summary_df, _ = baseline_summary
    run = AnalysisRun(id=new_id("run"), dataset_label="parity-test", resolver_version=RESOLVER_VERSION,
                       status="done")

    seen_statuses = {"pf32": set(), "wp": set()}
    for _, row in summary_df.iterrows():
        _, evidence, _ = adapt_contig(row, analysis_run_id=run.id)
        by_method = {e.method: e for e in evidence}

        for method in ("pf32", "wp"):
            ev = by_method[method]
            seen_statuses[method].add(ev.status)
            name = row.get(f"plasmid_name_{method}")
            if pd.isna(name):
                assert ev.status == "no_hit"
                assert ev.target_reference_id is None
            else:
                assert ev.status in {"hit", "below_threshold"}
                assert ev.target_reference_id is not None

    # The bundled genome is real and varied enough to exercise more than one
    # status per method -- if this ever collapses to a single status, the
    # fixture (or the adapter) needs a second look.
    assert len(seen_statuses["pf32"]) > 1 or len(seen_statuses["wp"]) > 1


def test_query_intervals_survive_the_tsv_round_trip(baseline_summary):
    """summary_all_calls.tsv stringifies query_intervals; the adapter must parse
    it back into real [[start, end], ...] lists, not swallow it or leave a string."""
    summary_df, _ = baseline_summary
    run = AnalysisRun(id=new_id("run"), dataset_label="parity-test", resolver_version=RESOLVER_VERSION,
                       status="done")

    had_any_intervals = False
    for _, row in summary_df.iterrows():
        _, evidence, _ = adapt_contig(row, analysis_run_id=run.id)
        for ev in evidence:
            intervals = ev.metrics.get("query_intervals")
            assert isinstance(intervals, list)
            for interval in intervals:
                assert isinstance(interval, list) and len(interval) == 2
                had_any_intervals = True

    assert had_any_intervals
