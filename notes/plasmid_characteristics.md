# Borrelia plasmid characteristics

**Date:** 2026-11-13
**Context:** Requested during Phase 3/5 evidence-expansion work, as a reference for
what each named replicon actually carries and how confidently that generalizes
across the species complex.

## Scope — read this before the table

Gene function and the biological narrative below come from classic
*B. burgdorferi* **sensu stricto** literature — almost all of it strain B31
specifically (Fraser et al. 1997, *Nature* 390:580-586, the original genome/
plasmid paper; Casjens et al. 2000, *Mol Microbiol* 35:490-516, paralogous
gene families; Stewart et al. 2001, *Mol Microbiol* 39:714-21, cp9; Tourand et
al. 2009, *J Biol Chem* 284:7264-7272, telomeres — the same sources already
cited in `evidence/terminal.py` and `evidence/gene_content.py`). It is **not**
a verified *sensu lato* (the whole Lyme-borreliosis species complex, ~22
genospecies) analysis.

The "genospecies observed" column is the one part of this table grounded
directly in data rather than literature: it's a live count from this
project's own curated WP reference pool
(`src/plasmid_caller/db/blast_parsing_dict.pkl`, 1161 references across 22
genospecies as of the Phase 3 curation work this session). It answers "how
many genospecies have a reference carrying *this exact label* in our pool" —
not "does this plasmid exist in that genospecies." A low count usually means
**the numbered name is burgdorferi-centric nomenclature that hasn't been
unified across genospecies**, not that the underlying biology (e.g. a
vls-locus-carrying plasmid) is absent elsewhere. This exact ambiguity is why
Phase 3 found compound labels like `cp32-1+5` and why `lp28-1` specifically
reads as burgdorferi/afzelii-only below.

Regenerate the "genospecies observed" numbers with:

```python
from plasmid_caller.references.inventory import build_wp_reference_records
import collections
refs = build_wp_reference_records()
counts = collections.Counter()
for r in refs:
    if r.name == "lp54":
        counts[r.genospecies] += 1
```

## Chromosome

| | |
|---|---|
| Topology | Linear (one of the few known linear bacterial chromosomes — the reason ResT/telomere biology exists at all) |
| Length | ~900-922 kb |
| Genospecies observed | 22 / 22 (110 refs) |
| Key genes | Core housekeeping genome |
| Notes | Carries its own hairpin telomeres, graded by `terminal_evidence` exactly like a linear plasmid. |

## Linear plasmids (lp)

| Plasmid | Genospecies observed | Key genes / function | Notes |
|---|---|---|---|
| **lp54** | 22 / 22 (89 refs) | `ospA`/`ospB` (tick-phase surface proteins, original Lyme vaccine target); tick-transmission and complement-regulator-acquiring (CRASP) genes | Near-universal, rarely lost. Consistently Tier A and collinear in this project's own evidence. |
| **lp17** | 22 / 22 (86 refs) | Surface lipoproteins contributing to infectivity (knockout studies show reduced infectivity) | As broadly represented as lp54/cp26 in our pool. |
| **lp25** | 16 / 22 (37 refs) | `pncA` (nicotinamidase) — required for mammalian infectivity | Classic "lost in culture-adapted strains" plasmid; infectivity drops when it's lost. |
| **lp36** | 17 / 22 (66 refs) | Various `bba`-family lipoproteins | |
| **lp28-3** | 14 / 22 (58 refs) | Variably characterized | Broadest-represented lp28 variant in our pool. |
| **lp28-4** | 12 / 22 (37 refs) | Variably characterized | |
| **lp38** | 9 / 22 (28 refs) | Various `bba`-family lipoproteins | |
| **cp32-***-adjacent `lp56`¹ | 4 / 22 (17 refs) | Variable | B31's own lp56 (NC_000956.1) carries a second PF32 locus — our resolver flags this `structural_variant="fusion"` rather than blending it into one label. |
| **lp28-2** | 6 / 22 (14 refs) | Variably characterized | |
| **lp28-1** | **2 / 22** (12 refs: 11 burgdorferi, 1 afzelii) | `vlsE` — the antigenic-variation locus central to immune evasion during mammalian infection | Famously unstable in vitro (frequently lost on passage). Confirmed directly (synteny evidence) to carry an internal duplication of the partition-block region. B31's own copy has a genuinely absent 5′ telomere despite a clean 3′ — a real structural quirk of that specific reference, not a detector bug. The narrow genospecies count here is almost certainly nomenclature, not biology — other genospecies likely carry an analogous vls-locus plasmid under a different/unresolved label. |
| **lp21** | **1 / 22** (2 refs, both burgdorferi) | Limited distinct characterization | This exact label appears essentially B31-specific in our pool. |
| **lp5** | **1 / 22** (2 refs, both burgdorferi) | Minimal — confirmed directly (gene-content evidence) to carry only PF02414 of the three partition-block genes; PF02890 and PF49 are genuinely absent | Smallest linear plasmid in B31; a minimized replicon. |

¹ lp56 isn't a cp32 plasmid; the dash groups it near the cp32 entries below only because of the fusion finding.

## Circular plasmids (cp)

| Plasmid | Genospecies observed | Key genes / function | Notes |
|---|---|---|---|
| **cp26** | 22 / 22 (85 refs) | `ospC` (major early-infection virulence factor, primary serodiagnostic antigen); **`resT`**, the telomere resolvase that processes every linear replicon's hairpin ends | Essentially essential — present in every isolate. Can't be cured without losing the enzyme that maintains every linear plasmid's and the chromosome's own telomeres. |
| **cp32-1, -3, -4, -6, -7, -9** (and further numbered variants through at least -13) | 11-14 genospecies each (22-35 refs each) | `erp` gene family (`erpA`/`erpP`/`erpC`, OspE/OspF-related) — complement evasion via Factor H binding | Derived from a lysogenic phage (ΦBB1/BPP). One strain commonly carries several distinct cp32 variants simultaneously. Paralogs are extremely similar to each other — confirmed directly: this is exactly where Phase 3's held-out classification testing found its ~21% baseline misclassification rate, a known hard problem for whole-plasmid BLAST, not a curation bug. 31 of 1161 WP references in our pool even carry an unresolved compound label (e.g. `cp32-1+5`) because BLAST/the legacy caller couldn't cleanly separate two near-identical candidates. |
| **cp9** | 13 / 22 (22 refs) | Confirmed directly (gene-content evidence): carries PF02414/PF02890/PF49 but **no PF32** at all | One of the smallest replicons; matches Stewart et al. 2001's description of cp9's minimal 3.3 kb autonomous-replication fragment. Not always present across strains. |

## Gene families that cut across plasmids

- **PF32 (ParA-like, Pfam PF01656) + PF49/PF50/PF57/PF62** (Casjens et al. 2000
  paralogous families, partition/replication) — the syntenic block
  `gene_content.py`/`synteny.py` are built around. PF32 is absent from cp9 and
  reduced on lp5; everywhere else it sits in a tight, consistently-ordered
  block with PF02414 and PF02890 (this project's verified proxies for two of
  the Casjens families — the exact PF50/57/62 mapping needs a paywalled
  supplementary table, so these are named by their own real Pfam accession
  instead).
- **`erp`/OspE/OspF family** — cp32-specific, complement evasion.
- **`vls`/`vlsE`** — lp28-1 (in burgdorferi/afzelii nomenclature), antigenic variation.
- **`ospA`/`ospB`** — lp54, tick-phase.
- **`ospC`** — cp26, early mammalian infection.
- **Telomeres (box1/box2/box3)** — every linear replicon's ends, processed by
  cp26's `resT`; absent by definition on every circular one (confirmed
  directly: 475/1161 circular WP references show no FASTA-only circular
  signal, consistent across the whole pool).
