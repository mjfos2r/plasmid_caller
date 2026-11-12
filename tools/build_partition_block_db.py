#!/usr/bin/env python3
"""Build the 'partition_block' reference set: PF49, PF02414, PF02890 across
every classic B31 plasmid, as protein sequences for a blastx-searchable
reference database -- the gene-content evidence counterpart to the existing
pf32 database (which this deliberately does NOT touch or merge with).

Background (see the development plan's Phase 4 discussion): Casjens et al.
2000 (Mol Microbiol 35:490-516) defined paralogous families PF32 (ParA-like),
PF49, PF50, PF57 and PF62 as the genes implicated in B. burgdorferi plasmid
replication/partition maintenance. GenBank's own B31 annotation text reliably
labels PF32 and PF49 explicitly, but PF50/PF57/PF62 are essentially absent
from the submitted text -- exhaustive search found exactly one hit for PF57
anywhere in the 22-replicon genome (a dead pseudogene on the chromosome) and
zero for PF50/PF62.

What IS real and verifiable: every B31 plasmid carrying PF32 (Pfam PF01656)
also carries two further genes in the same tight syntenic block, identified
not by text label (which GenBank never gives them) but by their own Pfam
domain match -- PF02414 (GenBank text: "BBC01", a locus-naming leftover, not
a real family name) and PF02890 ("borrelia family of unknown function").
This lines up with Stewart et al. 2001 (Mol Microbiol 39:714-21, PMID
11169111): cp9's minimal 3.3kb autonomous-replication fragment has exactly
three ORFs, and cp9 itself (which has no PF32 at all) carries exactly one
copy each of PF02414, PF02890, and PF49 in that same tight arrangement.

This script does NOT assert that PF02414/PF02890 correspond to specific
Casjens PF50/PF57/PF62 numbers -- that mapping would need his original,
paywalled supplementary table. They are included and named by their actual,
verified Pfam domain accession instead.

Usage:
    python tools/build_partition_block_db.py

Requires network access to NCBI eutils, and `makeblastdb` on PATH (or
findable via plasmid_caller's own BlastManager).
"""
import json
import re
import sys
import urllib.request
from pathlib import Path

from Bio import SeqIO

from plasmid_caller.evidence.gene_content import FAMILY_BY_PFAM

OUT_DIR = Path(__file__).resolve().parents[1] / "src" / "plasmid_caller" / "db" / "partition_block"

ACCESSIONS = {
    "chromosome": "AE000783.1", "lp5": "AE001583.1", "cp9": "AE000791.1",
    "lp17": "AE000793.2", "lp21": "AE001582.2", "lp25": "AE000785.1",
    "cp26": "AE000792.1", "lp28-1": "AE000794.2", "lp28-2": "AE000786.1",
    "lp28-3": "AE000784.1", "lp28-4": "AE000789.1", "cp32-1": "AE001575.1",
    "cp32-3": "AE001576.1", "cp32-4": "AE001577.1", "cp32-6": "AE001578.1",
    "cp32-7": "AE001579.1", "cp32-8": "AE001580.1", "cp32-9": "AE001581.1",
    "lp36": "AE000788.1", "lp38": "AE000787.1", "lp54": "AE000790.2",
    "lp56": "AE001584.1",
}

# FAMILY_BY_PFAM (Pfam domain accession -> family name) lives in
# plasmid_caller.evidence.gene_content now -- that module's annotation-based
# gene-content evidence generator needs the exact same mapping this script
# used to build the reference set, so it's the canonical home, not here.


def fetch_gbff(path: Path) -> None:
    ids = ",".join(ACCESSIONS.values())
    url = (f"https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi"
           f"?db=nuccore&id={ids}&rettype=gb&retmode=text")
    print(f"Fetching {len(ACCESSIONS)} B31 replicons from NCBI...")
    urllib.request.urlretrieve(url, path)


def pfam_and_cds(rec, gene_feature):
    locus = gene_feature.qualifiers.get("locus_tag", ["?"])[0]
    for f in rec.features:
        if f.type == "CDS" and f.qualifiers.get("locus_tag", [None])[0] == locus:
            text = " ".join(f.qualifiers.get("note", []) + f.qualifiers.get("product", []))
            m = re.search(r"PF\d{5}", text)
            return (m.group(0) if m else None), f
    return None, None


def pseudogene_pfam(gene_feature):
    """Pseudogenes have no CDS; their family hint lives on the gene feature's own note."""
    text = " ".join(gene_feature.qualifiers.get("note", []))
    m = re.search(r"PF\d{5}", text)
    return m.group(0) if m else None


def main():
    gbff_path = OUT_DIR / "_source_b31.gbff"
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    if not gbff_path.is_file():
        fetch_gbff(gbff_path)

    name_by_accession = {v: k for k, v in ACCESSIONS.items()}
    records = list(SeqIO.parse(gbff_path, "genbank"))

    sequences = {fam: [] for fam in FAMILY_BY_PFAM.values()}
    pseudogenes = []

    for rec in records:
        plasmid = name_by_accession.get(rec.id, rec.id)
        for g in (f for f in rec.features if f.type == "gene"):
            locus = g.qualifiers.get("locus_tag", ["?"])[0]
            is_pseudo = "pseudo" in g.qualifiers
            start, end, strand = int(g.location.start), int(g.location.end), g.location.strand

            if is_pseudo:
                pfam = pseudogene_pfam(g)
                fam = FAMILY_BY_PFAM.get(pfam)
                if fam:
                    pseudogenes.append({"family": fam, "accession": rec.id, "plasmid": plasmid,
                                         "locus_tag": locus, "start": start + 1, "end": end,
                                         "strand": strand})
                continue

            pfam, cds = pfam_and_cds(rec, g)
            fam = FAMILY_BY_PFAM.get(pfam)
            if not fam or cds is None:
                continue

            protein = cds.qualifiers.get("translation", [None])[0]
            if not protein:
                nt = rec.seq[start:end]
                if strand == -1:
                    nt = nt.reverse_complement()
                protein = str(nt.translate(table=11, to_stop=True))

            header = f"{locus}_B31_{plasmid}_{fam.upper()}_X"
            sequences[fam].append((header, protein, rec.id, plasmid, locus))

    combined_fasta = OUT_DIR / "partition_block.fasta"
    parsing_dict = {}
    with open(combined_fasta, "w") as out:
        for fam, entries in sequences.items():
            for header, protein, accession, plasmid, locus in entries:
                out.write(f">{header}\n{protein}\n")
                parsing_dict[header] = {"family": fam, "strain": "B31", "plasmid": plasmid,
                                         "locus_tag": locus, "source_accession": accession}

    with open(OUT_DIR / "parsing_dict.json", "w") as out:
        json.dump(parsing_dict, out, indent=2, sort_keys=True)

    with open(OUT_DIR / "pseudogenes.json", "w") as out:
        json.dump(pseudogenes, out, indent=2, sort_keys=True)

    total = sum(len(v) for v in sequences.values())
    print(f"Wrote {total} sequences across {len(sequences)} families to {combined_fasta}")
    for fam, entries in sequences.items():
        print(f"  {fam}: {len(entries)} sequences")
    print(f"Logged {len(pseudogenes)} known pseudogenes (excluded from the db) to pseudogenes.json")
    print("\nNext: makeblastdb -in partition_block.fasta -dbtype prot -out partition_block "
          "(run from within db/partition_block/)")


if __name__ == "__main__":
    sys.exit(main())
