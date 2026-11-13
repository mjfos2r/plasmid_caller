"""Phase 6 benchmark runner: build a held-out WP+PF32 reference pool
excluding every benchmark strain (see benchmark_set.py), classify each
strain's own replicons against it through the real pipeline, and report
accuracy separately by axis -- the breakdown the development plan's Phase 6
explicitly asks for, not one blended score.

This is deliberately NOT a pytest test: it rebuilds two real BLAST
databases and runs the full CLI once, which takes real minutes. The
development plan's benchmark is an evaluation process you run and read a
report from, not a pass/fail gate on every commit (tests/test_benchmark_set.py
covers the cheap, structural parts -- strain selection, held-out splitting
-- under the normal test suite). Run this directly:

    uv run python -m plasmid_caller.benchmark.runner

NOT covered by this benchmark (deliberately scoped out): topology/
completeness agreement with ground truth, and precision/recall for
structural-variant detection. Both need independently-validated truth
labels ("this specific assembly really is complete", "this really is a
known fusion") that this project doesn't have yet -- this run reports
structural-variant flags as raw counts (informational), not as a scored
axis, rather than inventing ground truth to score against.
"""
import shutil
import subprocess
import sys
from pathlib import Path

import pandas as pd

from ..blast_manager import BlastManager
from ..evidence import adapt_contig
from ..models import new_id
from ..references.inventory import DB_DIR, load_wp_parsing_dict, pf32_reference_sequences
from ..references.completeness_survey import wp_reference_sequences
from ..resolver import parse_family_name, resolve_classification
from .benchmark_set import held_out_accessions, select_benchmark_strains

DEFAULT_WORKDIR = Path("/tmp/plasmid_caller_phase6_benchmark")


def _write_fasta(path, sequences: dict) -> None:
    with open(path, "w") as f:
        for acc, seq in sequences.items():
            f.write(f">{acc}\n{seq}\n")


def build_held_out_database(out_dir: Path, *, excluded_wp_ids, excluded_pf32_ids,
                             wp_sequences, pf32_sequences, blast_manager=None) -> None:
    """A full db directory (wp/, pf32/, metadata), with every accession in
    `excluded_wp_ids`/`excluded_pf32_ids` removed from its pool."""
    blast_manager = blast_manager or BlastManager()
    if out_dir.exists():
        shutil.rmtree(out_dir)
    (out_dir / "wp").mkdir(parents=True)
    (out_dir / "pf32").mkdir(parents=True)

    # -parse_seqids matters, not cosmetic: without it, a hit's reported id is
    # a generic "gnl|BL_ORD_ID|N" ordinal with no accession recoverable from
    # it, which broke PF32 name resolution entirely the first time this
    # benchmark ran (every PF32 call came back "unknown", which cascaded
    # into a false ~85% ambiguous rate). rebuild_database.sh's own
    # makeblastdb calls always pass this -- match it here.
    wp_fasta = out_dir / "wp" / "wp.fna"
    _write_fasta(wp_fasta, {acc: seq for acc, seq in wp_sequences.items() if acc not in excluded_wp_ids})
    blast_manager.run_blast_command("makeblastdb", **{"in": str(wp_fasta)}, dbtype="nucl", parse_seqids=True,
                                     title="wp", out=str(out_dir / "wp" / "wp"))

    pf32_fasta = out_dir / "pf32" / "pf32.faa"
    _write_fasta(pf32_fasta, {acc: seq for acc, seq in pf32_sequences.items() if acc not in excluded_pf32_ids})
    blast_manager.run_blast_command("makeblastdb", **{"in": str(pf32_fasta)}, dbtype="prot", parse_seqids=True,
                                     title="pf32", out=str(out_dir / "pf32" / "pf32"))

    shutil.copy(DB_DIR / "blast_parsing_dict.pkl", out_dir / "blast_parsing_dict.pkl")
    shutil.copy(DB_DIR / "reference_taxa.tsv", out_dir / "reference_taxa.tsv")


def run_pipeline(query_fasta: Path, database_dir: Path, output_dir: Path, threads: int = 4) -> pd.DataFrame:
    if output_dir.exists():
        shutil.rmtree(output_dir)
    subprocess.run([sys.executable, "-c", f"""
import sys
sys.argv = ['plasmid_caller', '-i', '{query_fasta}', '-o', '{output_dir}', '-t', '{threads}', '--quiet',
            '--database', '{database_dir}']
from plasmid_caller.main import main
sys.exit(main())
"""], check=True, capture_output=True)
    return pd.read_csv(output_dir / "summary_all_calls.tsv", sep="\t")


def evaluate(summary_df: pd.DataFrame, wp_parsing_dict: dict, *, analysis_run_id: str | None = None) -> pd.DataFrame:
    """One row per contig with ground truth (`name`/`genospecies` from
    `wp_parsing_dict`), the legacy call, and the new resolver's call."""
    analysis_run_id = analysis_run_id or new_id("run")
    rows = []
    for _, row in summary_df.iterrows():
        truth = wp_parsing_dict.get(row["contig_id"])
        if truth is None:
            continue
        sequence_record, evidence, legacy_cls = adapt_contig(row, analysis_run_id=analysis_run_id)
        new_cls = resolve_classification(evidence, analysis_run_id=analysis_run_id, sequence_record=sequence_record)
        true_major, true_sub = parse_family_name(truth["name"])
        rows.append({
            "contig_id": row["contig_id"], "genospecies": truth["genospecies"], "true_name": truth["name"],
            "true_major": true_major, "true_sub": true_sub,
            "legacy_call": legacy_cls.major_family, "legacy_unclassified": legacy_cls.uncertainty == "unclassified",
            "new_major": new_cls.major_family, "new_sub": new_cls.subfamily,
            "new_uncertainty": new_cls.uncertainty, "new_structural_variant": new_cls.structural_variant,
        })
    return pd.DataFrame(rows)


def summarize(results: pd.DataFrame) -> dict:
    """The plan's own requested breakdown: major-family accuracy, subfamily
    accuracy, uncertainty-reporting quality, coverage, confident-wrong rate
    -- reported separately, not blended into one score."""
    n = len(results)
    resolvable = results[results["true_major"].notna()]
    # Confident-wrong is only a fair question against a resolvable ground
    # truth -- a compound/unparseable true label (e.g. "cp32-1+5") was never
    # a single answer to get "right" in the first place, so judging a
    # confident single-family call against it would wrongly count correct
    # behavior as a failure.
    confident_resolvable = resolvable[resolvable["new_uncertainty"].isna()]
    with_subfamily = results[results["true_sub"].notna()]

    return {
        "n_contigs": n,
        "n_genospecies": results["genospecies"].nunique(),
        "legacy_exact_match_rate": (results["legacy_call"] == results["true_name"]).mean(),
        "major_family_accuracy": (resolvable["new_major"] == resolvable["true_major"]).mean() if len(resolvable) else None,
        "subfamily_accuracy": (with_subfamily["new_sub"] == with_subfamily["true_sub"]).mean() if len(with_subfamily) else None,
        "unclassified_rate": (results["new_uncertainty"] == "unclassified").mean(),
        "ambiguous_rate": (results["new_uncertainty"] == "ambiguous").mean(),
        "coverage_resolvable_rate": (results["new_uncertainty"].isna()).mean(),
        "confident_wrong_rate": (
            (confident_resolvable["new_major"] != confident_resolvable["true_major"]).mean()
            if len(confident_resolvable) else None
        ),
        "structural_variant_counts": results["new_structural_variant"].value_counts(dropna=True).to_dict(),
        "major_family_accuracy_by_genospecies": (
            resolvable.groupby("genospecies")[["new_major", "true_major"]]
            .apply(lambda g: (g["new_major"] == g["true_major"]).mean())
            .sort_values().to_dict() if len(resolvable) else {}
        ),
    }


def print_report(summary: dict) -> None:
    print(f"Benchmark: {summary['n_contigs']} contigs across {summary['n_genospecies']} genospecies\n")
    print(f"  legacy exact-string-match rate:  {summary['legacy_exact_match_rate']:.1%}")
    print(f"  major-family accuracy (new):     {summary['major_family_accuracy']:.1%}")
    print(f"  subfamily accuracy (new):        {summary['subfamily_accuracy']:.1%}")
    print(f"  coverage (not unclassified):     {summary['coverage_resolvable_rate']:.1%}")
    print(f"  unclassified rate:               {summary['unclassified_rate']:.1%}")
    print(f"  ambiguous rate:                  {summary['ambiguous_rate']:.1%}")
    print(f"  confident-but-wrong rate:        {summary['confident_wrong_rate']:.1%}")
    print(f"  structural_variant flags:        {summary['structural_variant_counts']}")
    print("\n  major-family accuracy by genospecies (worst first):")
    for genospecies, accuracy in summary["major_family_accuracy_by_genospecies"].items():
        print(f"    {genospecies:18s} {accuracy:.1%}")


def main(workdir: Path = DEFAULT_WORKDIR) -> dict:
    strains = select_benchmark_strains()
    wp_ids, pf32_ids = held_out_accessions(strains)

    wp_parsing_dict = load_wp_parsing_dict()
    wp_sequences = wp_reference_sequences()
    pf32_sequences = pf32_reference_sequences()

    print(f"Held out {len(strains)} strains across {len(strains)} genospecies "
          f"({len(wp_ids)} WP + {len(pf32_ids)} PF32 references excluded).")

    database_dir = workdir / "database"
    build_held_out_database(database_dir, excluded_wp_ids=wp_ids, excluded_pf32_ids=pf32_ids,
                             wp_sequences=wp_sequences, pf32_sequences=pf32_sequences)

    query_fasta = workdir / "query.fna"
    workdir.mkdir(parents=True, exist_ok=True)
    _write_fasta(query_fasta, {acc: seq for acc, seq in wp_sequences.items() if acc in wp_ids})

    summary_df = run_pipeline(query_fasta, database_dir, workdir / "run")
    results = evaluate(summary_df, wp_parsing_dict)
    summary = summarize(results)
    print_report(summary)
    results.to_csv(workdir / "benchmark_results.tsv", sep="\t", index=False)
    return summary


if __name__ == "__main__":
    main()
