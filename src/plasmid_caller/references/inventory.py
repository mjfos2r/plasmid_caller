"""Phase 3 Part A: inventory the reference pool that is actually installed
and operational (src/plasmid_caller/db/{wp,pf32}) as canonical
ReferenceRecord objects.

This is deliberately scoped to faithful inventory-building from the real,
live curation metadata already maintained by the legacy pipeline
(reference_taxa.tsv, blast_parsing_dict.pkl -- see taxonomy.py, which reads
these same two files as the actual ground truth the CLI runs against) and
the BLAST databases themselves -- not yet to quality tiering (Part C) or
multi-representative selection (Part D). Those both need real completeness/
topology evidence against each reference sequence first (Part B), which is
the natural next step: terminal_evidence/completeness_evidence already exist
from Phase 4 and apply here completely unchanged, since a reference is just
a SequenceRecord like any other.

IMPORTANT: there is a SEPARATE, smaller, stale copy of this metadata at the
repo root (taxon_metadata/) -- a leftover from an earlier build, not what
main.py actually loads (see main.py's `_db_path`/`dbs_dir` resolution,
which points at src/plasmid_caller/db/). Checked directly: the repo-root
copy disagreed with the live one by 93 accessions before this module was
written. Always read from DB_DIR (src/plasmid_caller/db/), never
taxon_metadata/.

Per the plan's guardrail ("keep reference inclusion decisions auditable"),
every reference actually present in the live BLAST db gets a
ReferenceRecord here -- nothing is silently dropped. A compound
compatibility-family label like "cp32-1+5" (BLAST/the legacy caller
couldn't cleanly separate this WP reference's call between two
near-identical cp32 paralogs -- a known hard case for this family, not a
parsing bug; 31 of 1161 WP references carry one) is preserved verbatim in
`name` rather than guessed at here. Resolving one of those needs the same
kind of per-case percent-identity comparison new_db/pf32_name_corrections.tsv
already documents for a couple of analogous PF32 cases -- not something to
invent in a bulk pass. flag_ambiguous_pf32_calls() surfaces them for that
follow-up review instead.
"""
import csv
import json
import pickle
import re
from pathlib import Path

from ..blast_manager import BlastManager
from ..models import ReferenceRecord

DB_DIR = Path(__file__).resolve().parents[1] / "db"
DEFAULT_WP_DATABASE = DB_DIR / "wp" / "wp"
DEFAULT_PF32_DATABASE = DB_DIR / "pf32" / "pf32"
DEFAULT_WP_PARSING_DICT = DB_DIR / "blast_parsing_dict.pkl"
DEFAULT_REFERENCE_TAXA = DB_DIR / "reference_taxa.tsv"

# Mirrors tools/format_plasmid_headers.py's own TYPE/existing_pf32_label --
# that is "the existing caller's" authoritative label-parsing logic for a
# PF32 reference_id, per that script's own comment. Duplicated rather than
# imported: tools/ is a standalone, standard-library-only script directory,
# not an importable part of this package.
_PF32_TYPE = re.compile(r"chromosome|(?:lp|cp)\d{1,2}(?:[-+#](?:lp|cp)?\d{1,2})*")


def _plasmid_from_pf32_id(reference_id: str) -> str | None:
    if "HO14_NovelPFam32_DatabaseShortContig" in reference_id:
        return "HO14_NovelPFam32"
    matches = _PF32_TYPE.findall(reference_id.replace("_", "-"))
    return matches[0] if matches else None


def _default_release(njs_path: Path, source_db: str) -> str | None:
    """`source_db-YYYY-MM-DD` from the BLAST db's own "last-updated" json
    sidecar (wp.njs / pf32.pjs), or None if that file isn't there -- never
    fabricated."""
    if not njs_path.is_file():
        return None
    last_updated = json.loads(njs_path.read_text()).get("last-updated", "")
    date = last_updated.split("T")[0]
    return f"{source_db}-{date}" if date else None


def load_wp_parsing_dict(path=DEFAULT_WP_PARSING_DICT) -> dict:
    with open(path, "rb") as f:
        return pickle.load(f)


def load_reference_taxa(path=DEFAULT_REFERENCE_TAXA) -> dict:
    """(database, reference_id) -> row, from reference_taxa.tsv."""
    with open(path, newline="") as f:
        return {(row["database"], row["reference_id"]): row
                for row in csv.DictReader(f, delimiter="\t")}


def _blastdbcmd_fasta_sequences(database, blast_manager=None) -> dict[str, str]:
    """accession -> full sequence (nucleotide or protein, whichever
    `database` is), read directly from a live BLAST db via blastdbcmd --
    shared by pf32_reference_sequences below and
    completeness_survey.wp_reference_sequences."""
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


def pf32_reference_sequences(database=DEFAULT_PF32_DATABASE, blast_manager=None) -> dict[str, str]:
    """accession -> protein sequence, read directly from the live PF32 BLAST db."""
    return _blastdbcmd_fasta_sequences(database, blast_manager)


def _pf32_lengths(database=DEFAULT_PF32_DATABASE, blast_manager=None) -> dict:
    """accession -> protein length, from blastdbcmd -- reference_taxa.tsv and
    the WP parsing dict don't carry a length field for PF32 (unlike WP, there
    is no separate pre-build manifest column for it either; the BLAST db
    itself is the only source)."""
    blast_manager = blast_manager or BlastManager()
    result = blast_manager.run_blast_command(
        "blastdbcmd", db=str(database), entry="all", outfmt="%a\t%l",
    )
    lengths = {}
    for line in result.stdout.splitlines():
        if not line.strip():
            continue
        accession, length = line.split("\t")
        lengths[accession] = int(length)
    return lengths


def build_wp_reference_records(*, parsing_dict=None, release: str | None = None) -> list[ReferenceRecord]:
    """One ReferenceRecord per entry in the live WP parsing dict."""
    parsing_dict = load_wp_parsing_dict() if parsing_dict is None else parsing_dict
    release = _default_release(DB_DIR / "wp" / "wp.njs", "wp") if release is None else release
    return [
        ReferenceRecord(
            id=reference_id, name=info["name"], source_db="wp",
            strain=info.get("strain") or None, genospecies=info.get("genospecies") or None,
            length=info.get("length"), release=release,
        )
        for reference_id, info in parsing_dict.items()
    ]


def build_pf32_reference_records(*, reference_taxa=None, lengths=None,
                                  release: str | None = None, blast_manager=None) -> list[ReferenceRecord]:
    """One ReferenceRecord per PF32 reference listed in reference_taxa.tsv.

    `name` is parsed from the reference_id itself via _plasmid_from_pf32_id
    (PF32 headers don't carry a separately-recorded plasmid-name field the
    way the WP parsing dict does) -- a reference_id this can't parse is
    skipped with its id, not guessed at or silently dropped unlabeled.
    """
    reference_taxa = load_reference_taxa() if reference_taxa is None else reference_taxa
    lengths = _pf32_lengths(blast_manager=blast_manager) if lengths is None else lengths
    release = _default_release(DB_DIR / "pf32" / "pf32.pjs", "pf32") if release is None else release

    records = []
    unparsed = []
    for (database, reference_id), row in reference_taxa.items():
        if database != "pf32":
            continue
        name = _plasmid_from_pf32_id(reference_id)
        if name is None:
            unparsed.append(reference_id)
            continue
        records.append(ReferenceRecord(
            id=reference_id, name=name, source_db="pf32",
            strain=row.get("strain") or None, genospecies=row.get("genospecies") or None,
            length=lengths.get(reference_id), release=release,
        ))
    if unparsed:
        raise ValueError(f"Could not parse a plasmid label from {len(unparsed)} PF32 reference_id(s): "
                          f"{unparsed} -- tools/format_plasmid_headers.py's TYPE regex needs updating, "
                          "or these ids are malformed.")
    return records


def is_compound_label(name: str) -> bool:
    """A compound, unresolved call across multiple plasmid types --
    "cp32-1+5" (explicit), or the same ambiguity written with dashes
    instead ("cp32-5-1", "cp32-3-lp25", "lp36-28-4"): found by the Phase 6
    benchmark as a real gap in the original "+"-only check -- these
    dash-joined names were silently treated as ordinary, clean subfamily
    labels everywhere (reference grouping, tiering, the resolver), when
    they're exactly the same kind of unresolved identity as the "+" ones.

    NOT the real structural "#" sub-numbering ("lp32-3#2", one dash) or an
    ordinary subfamily label ("lp28-1", one dash) -- checked directly
    against the live pool before picking ">= 2 dashes" as the rule: zero
    clean single-subfamily names have two dashes, so this doesn't misfire
    on real labels.
    """
    return "+" in name or name.count("-") >= 2


def flag_ambiguous_pf32_calls(records: list[ReferenceRecord]) -> list[ReferenceRecord]:
    """References whose `name` is a compound, unresolved call across
    multiple plasmid types -- candidates for the kind of per-case identity
    review new_db/pf32_name_corrections.tsv already documents, not
    something this module resolves itself."""
    return [r for r in records if is_compound_label(r.name)]
