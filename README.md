# weaver

<img src="https://raw.githubusercontent.com/populationgenomics/hgvs-weaver/main/docs/source/_static/weaver.svg" alt="weaver" width=200>

High-performance HGVS projection and validation engine.

Registered on PyPI as `hgvs-weaver`. Registered on Crates.io as `hgvs-weaver`.

## Overview

`weaver` parses HGVS descriptions, projects them between coordinate systems, predicts protein consequences, states
consequence terms, normalises them, renders them as SPDI and GA4GH VRS, and decides whether two descriptions name the
same change. The core is Rust; the Python package wraps it with typed exceptions and protocol-based data access, so it
needs no database.

### What it does

- **Parsing and formatting** of `g.`, `m.`, `c.`, `n.`, `r.` and `p.` descriptions: substitutions, deletions,
  insertions, duplications, delins, inversions, repeats (`[n]`) and identity; intronic offsets and CDS anchors (`c.-12`,
  `c.*5`, `c.88+2`); uncertain genomic breakpoints (`g.(?_100)_(200_?)del`); and the statements `p.?`, `p.(?)`, `p.0`,
  `p.Met1?`, `r.0`, `r.spl`, `r.=`, `r.(?)`, `c.=`. The grammar is checked rule by rule against the biocommons `hgvs`
  grammar table.
- **Projection** between systems through transcript models: `g.` to and from `c.`/`n.`, intronic positions included;
  `r.` to and from `c.`/`n.` (the same positions in RNA letters, with a change across an exon junction refused a genomic
  form); `c.` and `r.` to `p.`; `p.` back to `c.` for substitutions.
- **Protein consequences read from codons**, not from a protein-string diff: silent, missense, nonsense, in-frame
  changes written 3'-most, frameshifts with the distance to the new stop, stop losses as extensions, a stop formed
  inside inserted bases, selenocysteine `TGA` not read as a stop, the declared CDS end as the reference stop; a change
  to the start codon gives `p.(Met1?)`, a deleted CDS `p.0?`.
- **Consequence terms** for a `c.` or `n.` description on its transcript, in the Sequence Ontology terms Ensembl VEP
  reports and in its order of severity. They are read from the change, so every spelling of it has one answer: the
  coding terms from the same codon reading as the protein consequence, the splice terms by Ensembl's windows, and the
  UTR, intron, non-coding, upstream and downstream terms from where the changed bases lie. A change whose terms depend
  on how the transcript is then spliced, a change of length at the start codon or the stop codon, and a change in an
  exon aligned to the genome with a gap are refused with a typed reason, not given a fallback term.
  [How they are read](docs/source/consequence_terms.md).
- **Normalisation** by the 3' rule, cyclic over repeats, with insertions that repeat their neighbours written as
  duplications and a delins reduced to the edit it is first; on a transcript nothing moves across an exon junction; the
  bases an edit states are written bare; intronic edits and uncertain positions are left as written. **Written bases and
  residues** are checked against the sequence by every operation that reads them; one the reference lacks is an error.
- **Canonical alleles, SPDI and GA4GH VRS 2.0.** A canonical allele is a change on a sequence, trimmed and widened over
  its region of ambiguity, so every spelling of one change is one allele with one computed identifier (`ga4gh:VA.…`).
  `to_spdi_unambiguous`, `to_vrs` and `vrs_id` render it for nucleotide descriptions (on the genome) and protein
  descriptions (on the protein); `protein_vrs` gives the VRS Allele of a coding change's protein consequence,
  frameshifts and extensions included; deletions with uncertain breakpoints carry VRS `Range` bounds. `from_vrs` and
  `from_spdi` read VRS Alleles and SPDI back into normalised HGVS. Refget accessions come from a `Refget` lookup (a
  refget server, or any table) or are computed from the sequence.
- **Equivalence** with four verdicts, `Identity`, `Analogous`, `Different`, `Unknown`, judged by canonical alleles for
  nucleotide descriptions and by the protein each description leaves for protein ones, so `p.Tyr165Ter`,
  `p.Ala164_Tyr165insTer` and the `c.` deletion that causes them agree.
  [How it decides](docs/source/equivalence_logic.md).

[The choices weaver makes](docs/source/choices.md), and which tools agree with each, are listed in one place.

### Correctness through types

Positions are tagged integers: `GenomicPos`, `TranscriptPos` and `ProteinPos` are 0-based indices, `HgvsGenomicPos`,
`HgvsTranscriptPos` and `HgvsProteinPos` are the 1-based coordinates HGVS writes (with `c.` skipping the non-existent
position 0). Transcript positions carry an anchor (transcript start, CDS start, CDS end) and an optional intronic
offset, and resolve through one `TranscriptMapper`. Mixing systems is a compile error in Rust, not an off-by-one at run
time.

#### Examples

```python
import weaver

v = weaver.parse("NM_000051.3:c.123A>G")
print(v.format())  # NM_000051.3:c.123A>G

mapper = weaver.VariantMapper(provider)  # see Data Provider below; keep one, it caches

print(mapper.c_to_p(v))                                   # NP_000042.3:p.(Lys41Arg)
print(mapper.c_to_g(v))                                   # NC_000011.10:g.108227625A>G
print(mapper.normalize_variant(weaver.parse("NM_000051.3:c.4_5del")))  # NM_000051.3:c.5_6del

print(mapper.to_spdi_unambiguous(v))                      # NC_000011.10:108227624:A:G
allele = mapper.to_vrs(v)                                 # dict in the VRS 2.0 Allele schema
print(allele["id"])                                       # ga4gh:VA.…
print(mapper.from_vrs(allele))                            # NC_000011.10:g.108227625A>G

r = mapper.c_to_r(v)                                      # NM_000051.3:r.123a>g
print(mapper.c_to_p(r))                                   # the same protein prediction

level = mapper.equivalent_level(v, weaver.parse("NP_000042.3:p.Lys41Arg"), searcher)
print(level)                                              # EquivalenceLevel.Analogous
```

## Data Provider Implementation

Projection needs an object implementing the `DataProvider` protocol, which supplies transcript models and sequences.
[hgvs-weaver-data](https://github.com/populationgenomics/weaver-data-provider) implements it over a store built from
NCBI's published transcript alignments, with every placement NCBI publishes and NCBI's historical set of transcript
versions; `weaver.refseq.RefSeqDataProvider` implements it directly over a RefSeq GFF3 and FASTA (install
`hgvs-weaver[refseq]` for its `pysam` dependency); `weaver.refget.RefgetProvider` implements it over a GA4GH refget
server (for sequences) plus another provider for transcript models.

A `VariantMapper` caches the sequence blocks, refget accessions and identifier kinds it fetches for as long as it lives.
Build one and reuse it.

### Coordinate Expectations

When implementing a `DataProvider`, you must provide coordinates in the following formats:

- **Transcript Models**:

  - `cds_start_index`: The 0-based inclusive index of the first base of the start codon (A of ATG), or of the codon
    `c.1` is numbered from where `cds_start_initiates` is false, relative to the transcript start.
  - `cds_end_index`: The 0-based inclusive index of the last base of the stop codon relative to the transcript start.
  - `cds_start_open`, `cds_end_open` (optional, default false): the CDS runs off that end of the record, so the index
    there is the first or last coding base the record carries, not a start or stop codon. weaver refuses to number a
    position from an open end, and predicts no protein consequence that depends on it.
  - `cds_start_initiates` (optional, default true): translation initiates at the codon `cds_start_index` names, so
    residue 1 is Met whatever the codon. False for a coding sequence numbered from a first codon translation does not
    initiate at, as [MAVE-HGVS](https://www.mavedb.org/docs/mavehgvs/spec.html) numbers a target that is part of a
    protein: codon 1 is then read by the standard table. It cannot be true where `cds_start_open` is, nor `null`.
  - **Exons**:
    - `transcript_start`: 0-based inclusive start index in the transcript.
    - `transcript_end`: 0-based **exclusive** end index in the transcript.
    - `reference_start`: 0-based inclusive start index on the genome.
    - `reference_end`: 0-based inclusive end index on the genome.

- **Sequence Retrieval**:

  - `get_seq(ac, start, end, kind)`: Should return the sequence for accession `ac`. `start` and `end` are 0-based
    half-open (interbase) coordinates. `end` is `None` when the whole sequence from `start` is wanted (`seq[start:end]`
    handles this). A range past the end of the sequence returns the bases that exist.

### Python Protocol

```python
class DataProvider(Protocol):
    def get_transcript(self, transcript_ac: str, reference_ac: str | None) -> TranscriptData:
        """Return a dictionary matching the TranscriptData structure."""
        ...

    def get_seq(self, ac: str, start: int, end: int | None, kind: str | IdentifierType) -> str:
        """Fetch sequence for an accession; end=None means to the end. kind is an IdentifierType."""
        ...

    def get_symbol_accessions(self, symbol: str, source_kind: str, target_kind: str) -> list[tuple[str, str]] | list[tuple[IdentifierType, str]]:
        """Map an identifier to accessions of target_kind; kinds are 'g', 'c', 'p' or 'gene'.

        (symbol, 'gene', 'c') asks for a gene's transcripts ('ATM' -> [('transcript_accession', 'NM_000051.3')]),
        (symbol, 'gene', 'p') for its proteins, and (transcript, 'c', 'p') for a transcript's protein.
        """
        ...

    def get_identifier_type(self, identifier: str) -> str | IdentifierType:
        """Identify what type of identifier a string is (e.g., 'genomic_accession', 'gene_symbol')."""
        ...
```

### Rust

A provider written in Rust implements the `hgvs_weaver::DataProvider` trait and builds its models with constructors.
`ExonData::new` takes an exon's coordinates and cigar. `TranscriptData::new` takes the fields every model has, and reads
the CDS, where there is one, as starting at a start codon and ending at a stop codon the record carries;
`.with_cds_start(...)` and `.with_cds_end_open(true)` say otherwise, as `cds_start_initiates`, `cds_start_open` and
`cds_end_open` do in a dict. The model structs, like the crate's other public structs, are `#[non_exhaustive]`, so a
later release can add a field with a default without breaking a provider that builds them this way. The example is on
[`TranscriptData::new`](hgvs-weaver/src/data.rs).

### Refget

VRS identifies a sequence by its refget accession (`SQ.` + the sha512t24u digest of its bases). Pass a `Refget` lookup
to the mapper, `VariantMapper(provider, refget=lookup)`, and `to_vrs` asks it for accessions and `from_vrs` can name the
sequence behind one. Without it, accessions are computed by hashing the whole sequence (slow for a chromosome, cached
per mapper) and `from_vrs` needs the accession passed. A `RefgetProvider` is a `Refget` as well as a `DataProvider`.

```python
class Refget(Protocol):
    def get_refget_accession(self, ac: str) -> str | None: ...
    def get_accession_for_refget(self, refget: str) -> str | None: ...
```

## Dataset

This repository includes a dataset of 100,000 variants sampled from ClinVar (August 2025 release) for validation
purposes, located in `data/clinvar_variants_100k.tsv`.

**ClinVar License & Terms**: ClinVar data is public domain and available for use under the terms of the
[National Library of Medicine (NLM)](https://www.ncbi.nlm.nih.gov/home/about/policies/). Use of ClinVar data must adhere
to their [citation and data use policies](https://www.ncbi.nlm.nih.gov/clinvar/docs/maintenance_use/).

## Installation

```sh
pip install hgvs-weaver
```

## Usage

```python
import weaver

# Parse a variant
var = weaver.parse("NM_000051.3:c.123A>G")
print(var.ac)  # NM_000051.3
print(var.format())  # NM_000051.3:c.123A>G
```

## Validation

`weaver` has been extensively validated against ClinVar data to ensure accuracy and parity with biocommons hgvs.

### Running Validation

The validation run reads a GRCh38 store and genome built by `weaver-data-build` from
[hgvs-weaver-data](https://github.com/populationgenomics/weaver-data-provider): the current annotation release's shard
with NCBI's historical set of transcript versions stacked under it, so the variants ClinVar names on historical versions
project too. The gate, `weaver.cli.gate`, does the whole thing: it fetches NCBI's files, asks Entrez for each historical
version's status, cuts the shards, the store and the genome, runs the validation and compares the output with a baseline
run, row by row. Each step is skipped when its output is already there, so after the first run (a few gigabytes of
downloads, about twenty minutes of Entrez and fifteen of building) a rerun costs the validation alone, about half a
minute for the 100k set. The `gate` dependency group provides what it needs:

```sh
uv run --group gate python -m weaver.cli.gate --data data/gate \
    --variants data/clinvar_variants_100k.tsv \
    --baseline data/validation_release_0.7.0.tsv \
    --output data/validation_<label>.tsv
```

The comparison lists, for the SPDI, protein and equivalence columns, how many rows moved and in which direction (match
to mismatch, mismatch to match), with examples; the percentages alone hide a single moved row. The protein column is
weaver's text against its own in the baseline, and a moved protein is counted by the kind of edit each run writes it as
(`del -> Ter`, `delins -> fs`), so a change to how weaver writes a protein shows as rows moved by kind. The equivalence
columns include the verdict on biocommons hgvs's protein, since it is weaver's equivalence that judges it: a change to
equivalence can move that column alone. A column the baseline predates is reported absent rather than compared.

The validation judges ClinVar's protein description twice: against the protein weaver predicts from the nucleotide
description, and against the nucleotide description itself, which is the comparison a search across coordinate systems
makes. If equivalence carried through the prediction the two verdicts would agree; the comparison ends with the rows on
which they do not, with examples: contradictions (equivalent one way, `Different` the other) apart from differences of
verdict (`Identity` one way, `Analogous` the other), and both apart from rows only one of the two could judge.

The 100k sample is mostly substitutions, whose protein weaver writes one way; the deletions, duplications, insertions
and delins whose protein spelling weaver chooses are few in it. `--clinvar-proteins report.tsv` adds every coding indel
ClinVar lists with a protein, about 1.8 million, from its weekly `hgvs4variation.txt.gz`: weaver predicts each on
ClinVar's protein over the same store, in about three minutes on eight workers. The report counts how often weaver
spells the protein as ClinVar does, by the kind of ClinVar's edit, and with `--clinvar-proteins-baseline` an earlier
report compares row by row, a moved prediction counted by the kind of edit each run writes.

To run the validation against a store built elsewhere, `weaver.cli.validate` takes the store and genome directly,
locally or in a bucket; a bucket needs the store reader's GCS client, added with
`--with 'hgvs-weaver-data[gcs]==0.1.4'`, the version the gate group pins:

```sh
uv run --group gate python -m weaver.cli.validate data/clinvar_variants_100k.tsv \
    --output-file results.tsv \
    --store path/or/gs://bucket/grch38/store \
    --genome path/or/gs://bucket/grch38/genome
```

### Parsing Quality

Parsing is checked three ways, all in the test suite:

- **The biocommons `hgvs` grammar table**: 580 inputs over the 92 grammar rules the two grammars share, each required to
  be accepted or rejected as the table says. One difference is recorded on purpose: weaver accepts a stop inside an
  amino acid sequence (`insTerGlu`), which ClinVar writes.
- **Real-world strings**: a gauntlet of 31 descriptions collected from the wild, the HGVS specification's examples, and
  every description in the 100,000-variant ClinVar set, of which weaver parses all (biocommons hgvs rejects 394).
- **Properties**: a random canonical description round-trips through the parser and formatter, and arbitrary text never
  panics the parser. Fifteen such properties cover parsing, coordinates, normalisation, alleles and protein prediction.

The `r.` projections were cross-checked against VariantValidator on fourteen queries: every exonic case agreed on the
`r.`, `c.`, `g.` and `p.` descriptions.

<!-- markdownlint-disable MD033 -->

<!-- PERFORMANCE_GRAPH_START -->

<p align="center">
  <picture>
    <source media="(prefers-color-scheme: dark)" srcset="benchmark_results/performance_dark.svg">
    <source media="(prefers-color-scheme: light)" srcset="benchmark_results/performance_light.svg">
    <img alt="Performance Graph" src="benchmark_results/performance_light.svg" width="800">
  </picture>
</p>
<!-- PERFORMANCE_GRAPH_END -->
<!-- markdownlint-enable MD033 -->

### Validation Results (100,000 variants)

Summary of results comparing `weaver` and `biocommons hgvs` against ClinVar ground truth:

| Implementation  | Protein Identity | Protein Analogous | SPDI (Genomic) | Total Success | Parse Errors |
| :-------------- | :--------------: | :---------------: | :------------: | :-----------: | :----------: |
| weaver          |   **93.902%**    |    **4.928%**     |  **98.768%**   |  **98.830%**  |    **0**     |
| biocommons hgvs |     93.352%      |      4.890%       |    97.726%     |  **98.242%**  |     394      |

Transcripts absent from the RefSeq annotation (LRG, superseded versions): 1,126 (1.1%)

#### Protein Consequence Agreement

|                     | biocommons hgvs Match | biocommons hgvs Mismatch |
| :------------------ | :-------------------: | :----------------------: |
| **weaver Match**    |        93,351         |           551            |
| **weaver Mismatch** |           1           |          6,097           |

#### SPDI Agreement

|                     | biocommons hgvs Match | biocommons hgvs Mismatch |
| :------------------ | :-------------------: | :----------------------: |
| **weaver Match**    |        97,724         |          1,044           |
| **weaver Mismatch** |           2           |          1,230           |

#### Consequence Terms against Ensembl VEP

`weaver.cli.consequences` projects each description of the same sample to the genome, puts the genomic descriptions to
Ensembl's public VEP server over its RefSeq transcripts, and compares the terms where Ensembl annotates the same
transcript version. The server's answers are kept on disk as they came, each with the server, the release and the
options it was asked of, so a rerun asks only what the directory does not answer, and `--kept` compares from the kept
answers without asking anything. A directory holds the answers of one release, and the command refuses one whose answers
were asked of another. The first run makes about 500 requests and takes about forty minutes.

```sh
uv run --group gate python -m weaver.cli.consequences \
    --store data/gate/store --genome data/gate/genome \
    --variants data/clinvar_variants_100k.tsv \
    --oracle data/consequence-oracle --every-transcript
```

Against Ensembl release 116, on the description's own transcript:

|                           | Substitutions | Insertions, deletions, duplications, delins |
| :------------------------ | :------------ | :------------------------------------------ |
| Compared                  | 92,625        | 5,799                                       |
| Refused by weaver         | 253           | 62                                          |
| The same set of terms     | 92,372 (100%) | 5,445 (94.91%)                              |
| The same most severe term | 92,372 (100%) | 5,459 (95.15%)                              |

Most of the refusals are changes in an exon aligned to the genome with a gap. Most of the differences are one recorded
choice, a frameshift that makes a stop with the bases it changes being a `stop_gained` too. The comparison on every
transcript Ensembl annotates, 1.2 million pairs that reach introns, UTRs and non-coding transcripts, and each kind of
difference with its count are in
[the design's appendix](docs/source/consequence_terms.md#appendix-agreement-with-ensembl-vep).

## Type stubs

`weaver/_weaver.pyi` is generated by `stubloom` and committed, so consumers get types from the wheel without running
anything. Regenerate it after changing the Rust surface:

```bash
stubloom generate --module weaver._weaver --package hgvs-weaver-py --out weaver/_weaver.pyi --line-width 120 \
    --allow-any HGVSError.__new__.args \
    --allow-any ParseError.__new__.args \
    --allow-any UnsupportedOperationError.__new__.args \
    --allow-any ValidationError.__new__.args \
    --allow-any Variant.from_dict.d \
    --allow-any "Variant.to_dict return" \
    --allow-any Variant.validate.provider \
    --allow-any VariantMapper.__new__.provider \
    --allow-any VariantMapper.__new__.refget \
    --allow-any VariantMapper.consistent_variants.catalogue \
    --allow-any VariantMapper.equivalent.searcher \
    --allow-any VariantMapper.equivalent_level.searcher \
    --allow-any VariantMapper.g_to_c_all.searcher
```

Each `--allow-any` names a signature that takes or returns `Py<PyAny>`, which carries no type to translate. Giving those
parameters Rust newtypes named `DataProvider` and `TranscriptSearch` — the protocols they already satisfy in
`weaver/__init__.py` — would let the stub resolve them by itself and retire the flags.
