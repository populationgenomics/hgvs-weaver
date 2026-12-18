# Consequence Terms

**Related:** [`PRODUCT.md`](../PRODUCT.md), the principles this design keeps;
[`choices.md`](choices.md#consequence-terms), each rule here on which Ensembl answers otherwise, with its example and
tests; [`glossary.md`](glossary.md), the words used.

## Overview

`consequence_terms` states what a `c.` or `n.` description does to its transcript, in the Sequence Ontology terms that
Ensembl's Variant Effect Predictor (VEP) reports for a transcript: `missense_variant`, `splice_donor_variant`,
`5_prime_UTR_variant` and the like. It returns every term that holds, most severe first by Ensembl's order.

Three decisions shape it.

- A term comes from one of two readings. Where the change lies is read from the positions the description writes. What
  the change does to the protein is read from the codons of the edited transcript, by the same code that predicts the
  `p.` description.
- A change whose terms neither reading settles is refused with a typed reason. No fallback term is returned in its
  place.
- The terms are Ensembl's, and where weaver's reading of a change differs from Ensembl's the difference is a recorded
  choice.

On the 98,424 ClinVar descriptions that Ensembl VEP 116 annotates on the same transcript version, weaver states the same
set of terms for 92,623 of 92,624 substitutions and for 94.8% of the insertions and deletions, and refuses three. Most
of the differences come from one recorded choice: a frameshift whose first changed residue is a stop is also a
`stop_gained` ([Appendix](#appendix-agreement-with-ensembl-vep)).

## Background

A consequence term says, for one transcript, which part of it a change touches and what that does to the protein.
Ensembl publishes the list it uses, with a severity order, in its
[table of calculated consequences](https://www.ensembl.org/info/genome/variation/prediction/predicted_data.html). A
change can carry several terms on one transcript: a substitution in the last three bases of an exon is both a
`missense_variant` and a `splice_region_variant`. An application usually reads the most severe one.

An application that already uses weaver for the `c.` and `p.` descriptions of a change gets its terms from somewhere
else today, typically from a VEP server. The server holds its own set of transcripts, at the versions of its release, so
the terms can be about another version of a transcript than the one the `c.` description is written on. Everything the
terms need is already in weaver's hands: the exon structure of the transcript, whether a position is in a UTR, the
coding sequence or an intron and how far from an exon border, and the protein consequence read from the codons.

Ensembl defines the splice terms by fixed windows around an exon border, counted in bases:

| Term                                  | Bases                                                |
| :------------------------------------ | :--------------------------------------------------- |
| `splice_donor_variant`                | the first two of an intron                           |
| `splice_acceptor_variant`             | the last two of an intron                            |
| `splice_donor_5th_base_variant`       | the fifth of an intron                               |
| `splice_donor_region_variant`         | the third to the sixth of an intron                  |
| `splice_polypyrimidine_tract_variant` | the third to the seventeenth before an intron's end  |
| `splice_region_variant`               | the three exon bases beside an intron, and the third |
|                                       | to the eighth intron bases at either end             |

VEP reports `splice_region_variant` only where none of the donor, acceptor, fifth base and donor region terms holds, and
`intron_variant` only for a change that reaches past the two bases of a splice site.

## Non-goals

- **Terms across transcripts.** The most severe term over a gene's transcripts, or the choice of one transcript, is the
  application's. weaver answers for the transcript the description is written on.
- **Terms from a genomic description.** A `g.` description is projected onto a transcript first; the terms are read from
  the `c.` or `n.` description that results.
- **Terms that need data the transcript model does not carry.** `NMD_transcript_variant` needs a biotype,
  `mature_miRNA_variant` the position of the mature miRNA, and the regulatory terms a regulatory build.
- **Terms for structural changes.** `transcript_ablation`, `transcript_amplification`, `feature_elongation` and
  `feature_truncation` describe copy number and large rearrangements.
- **Ensembl's fallback terms.** VEP reports `coding_sequence_variant` where it reads no residue, and
  `incomplete_terminal_codon_variant` on a coding sequence that ends inside a codon. weaver refuses both situations.

## Design

### Two readings

A term is either about where a change lies or about what it does to the protein, and the two are read differently.

Where it lies is read from the positions the description writes. `c.88+5G>A` is at the fifth base of an intron whatever
the bases around it are. This keeps the rule that only `normalize` moves a change: a caller who wants the terms of the
3'-most spelling normalises first. Two details follow from HGVS. A duplication is the insertion of a copy after its last
base, so its place is the junction after the range it writes. A delins is read at the bases it changes, once the bases
it writes back unchanged at either end are taken off.

What it does to the protein is read from the edited transcript's codons. The reading knows the first residue that
changes, whether the frame shifts, whether the edit makes a stop of its own, and whether the reference's stop is still
read. It finds these from the two sequences and not from the spelling, so `c.13_15dup` and the insertion that makes the
same sequence have the same protein terms, and so do an insertion written just before the stop codon and the same bases
written inside it.

The two readings can describe one change at two places. An edit written in the 5'UTR whose 3'-most spelling changes the
start codon is `start_lost` with `5_prime_UTR_variant`. Both terms are true of it.

One term joins the two readings. `stop_retained_variant` says that a base of the stop codon was changed and the stop
remains, so it is stated for a change written in the coding sequence that leaves the protein and its stop as they were.
The same sequence written as an insertion after the stop codon is a `3_prime_UTR_variant` and nothing else.
`start_retained_variant` is never stated: by the protein reading, a change that leaves the first codon in place lies
before it or after it.

### Location terms

| The change lies                                       | Terms                                                  |
| :---------------------------------------------------- | :----------------------------------------------------- |
| in an exon, before the coding sequence                | `5_prime_UTR_variant`                                  |
| in an exon, after the coding sequence                 | `3_prime_UTR_variant`                                  |
| in an exon of a transcript with no coding sequence    | `non_coding_transcript_exon_variant`                   |
| in an exon, in the three bases beside an intron       | `splice_region_variant`, with the terms above or below |
| in an intron                                          | the splice terms of its windows, and `intron_variant`  |
| in an intron of a transcript with no coding sequence  | those, and `non_coding_transcript_variant`             |
| within 5,000 bases before the transcript's first base | `upstream_gene_variant`                                |
| within 5,000 bases after the transcript's last base   | `downstream_gene_variant`                              |

An insertion has no bases of its own in the reference, so it lies in a window when both bases beside it do; the
polypyrimidine tract alone counts an insertion with either base in it. Beside the two bases of a splice site an
insertion is in the splice region and the intron, not in the site: `c.88+2_88+3insA` leaves the donor's `GT` as it was.
These are Ensembl's rules, kept so that the windows mean what they mean there.

### Protein terms

For a change in the coding sequence, the term follows from what the reading finds.

| The reading finds                                                             | Term                       |
| :---------------------------------------------------------------------------- | :------------------------- |
| the start codon changed                                                       | `start_lost`               |
| the protein unchanged, by bases written as others                             | `synonymous_variant`       |
| the protein unchanged, by a change in the stop codon                          | `stop_retained_variant`    |
| as many bases written as replaced, one residue or more changed                | `missense_variant`         |
| a stop made before the reference's                                            | `stop_gained`              |
| the reference's stop no longer read, nothing before it changed                | `stop_lost`                |
| bases added or removed, not a multiple of three                               | `frameshift_variant`       |
| bases added, a multiple of three                                              | `inframe_insertion`        |
| bases removed, a multiple of three                                            | `inframe_deletion`         |
| bases replaced by another number of bases, the difference a multiple of three | `protein_altering_variant` |

`stop_gained` is stated beside `frameshift_variant`, `inframe_insertion`, `inframe_deletion` or
`protein_altering_variant` where the insertion or deletion makes the stop.

### Refusals

The product principle is an answer or an error, never a guess. Each refusal below is a change weaver can read, and whose
terms depend on something it does not know.

- **Across an exon border.** A change that covers exon bases and intron bases, or an insertion written between an exon's
  border and the base beyond it, changes how the transcript is spliced, and the terms follow from the splicing. VEP
  reports the windows it overlaps together with `coding_sequence_variant`. A range written from one exon into the next
  covers the intron between them, whatever bases it writes back, and is refused the same way. The transcript's first and
  last bases are borders too: an insertion there is in the transcript or in its flank, and nothing says which.
- **A whole exon.** A change that removes every base of an exon, or replaces them all by another number of bases, with
  or without the introns around it.
- **Across the start codon.** A change written from the 5'UTR into the coding sequence that leaves the start codon in
  place and changes a coding base: the protein consequence is `p.?`, which says nothing of that base. One that leaves
  the whole coding sequence as it was is a 5'UTR change however it is written.
- **Across the stop codon.** A change that loses the stop and also changes a residue before it, or an insertion or
  deletion at the stop codon that changes the protein and neither loses the stop nor only adds residues in frame before
  it. Whether the frame is kept means nothing once the count of bases includes the stop codon or the 3'UTR.
- **An alignment gap.** A change that touches bases only one of the transcript record and the genome holds is not one
  change on both sequences. Where such bases lie between a change and an exon border, the change is beside the border on
  one sequence and not on the other, and `splice_region_variant` cannot be decided.
- **A stop codon the reference reads through.** A coding sequence with an in-frame `TAG` or `TAA` before its stop is a
  read-through isoform. The protein reading follows a selenocysteine `TGA` into the edited sequence and no other stop
  codon ([Open questions](#open-questions)), so a coding change on such a transcript is refused.
- **An open coding sequence, or one with no stop codon.** The record lacks its start codon or its stop codon, or the
  transcript model declares a last codon that is not a stop, so the frame, the end of the protein or the UTR is not
  known.
- **Beyond the flank.** A change more than 5,000 bases from the transcript has no term on it.
- **A cis allele.** Its members are read one at a time; what they do together is not a set of terms.

A description that is not one change of written bases at an exact position has no terms either, and is refused as an
unsupported operation: an identity, an uncertain position, bases known only by their count or written as `N`, a repeat,
a copy number, a conversion. A transcript placed on no genome has no known exons and is refused as unplaced.

### What the terms are returned as

The core returns the terms as values of one type, ordered by Ensembl's severity, and the Python binding returns
Ensembl's spellings as strings, so that they compare directly with a VEP answer. A refusal is one error whose reason is
a value a caller can match on.

## Alternatives considered

- **A VEP reimplementation beside weaver.** A local annotator needs its own transcript cache, which is a second
  transcript set to keep at the versions of the store, and it answers the border cases with the same fallback terms as
  VEP. The terms weaver can state need only what it already reads.
- **Reading the terms from the `p.` description.** The text of `p.(Tyr5Ter)` does not say whether a frameshift or a
  substitution made the stop. The reading that writes the text knows, so the terms come from the reading.
- **Reading the location on the 3'-most spelling too.** One change would then have one set of terms. It would also move
  a change before answering about it, which no other operation but `normalize` does, and an intronic change cannot be
  shifted without the genome's bases.
- **Ensembl's terms at an exon border.** Stating `splice_donor_variant` with `coding_sequence_variant` for a deletion
  across a border would agree with VEP. It names where the change is and leaves what it does unsaid, in a form a caller
  cannot tell from an answer.

## Open questions

- **Mitochondrial transcripts.** The protein reading uses the standard genetic code, and a transcript model does not say
  which code its record is translated by. A transcript on the mitochondrial genome is therefore read wrongly, here and
  in `c_to_p`. A RefSeq store holds no such transcripts; an Ensembl store holds thirteen coding ones. Refusing them
  needs a field in the transcript model.
- **An insertion at an exon border.** `c.88dup`, written on the exon's last base, is read in the exon, as its protein
  consequence is. The same change written `c.88_88+1insA` is refused. A genomic insertion at a border projects to the
  second form.
- **A stop codon that is read through.** On a transcript whose coding sequence reads through a `TAG` or `TAA`, such as
  the long MPZ isoform `NM_001315491.2`, the protein reading takes that codon for a residue in the reference and for a
  stop in the edited sequence. `c_to_p` therefore predicts a nonsense change at the read-through codon for any change
  before it: `NM_001315491.2:c.543C>T`, a silent change at codon 181, is `p.(Sec249Ter)`. The terms are refused there
  until the reading follows the codon.

## Appendix: agreement with Ensembl VEP

The comparison is run by `python -m weaver.cli.consequences` over the store and genome the gate builds. Each of the
100,000 ClinVar descriptions of the gate's sample is projected to the genome as written, the genomic descriptions are
put to Ensembl's public REST server over its RefSeq transcripts, and the terms are compared where Ensembl annotates the
same transcript at the same version. The numbers below are from Ensembl release 116, asked on 18 December 2026, against
the store of RefSeq annotation RS_2024_08 with the historical set under it. The server's answers move with its releases,
so a later run can differ.

Of the 100,000 descriptions, 99,276 project to the genome; the rest are on transcripts the store does not hold. Ensembl
states terms on the description's own transcript and version for 98,424 of them. It annotates only another version for
22, does not hold the transcript for 407, and returns nothing for 423, which are repeats and identities that weaver does
not give terms either.

|                           | Substitutions    | Insertions, deletions, duplications, delins |
| :------------------------ | :--------------- | :------------------------------------------ |
| Compared                  | 92,625           | 5,799                                       |
| Refused by weaver         | 1                | 2                                           |
| The same set of terms     | 92,623 (99.999%) | 5,495 (94.79%)                              |
| The same most severe term | 92,624 (100%)    | 5,509 (95.03%)                              |

ClinVar's descriptions in this sample are nearly all in coding sequence, so that table says little about introns, UTRs
and non-coding transcripts. A second comparison projects each genomic description onto every RefSeq transcript Ensembl
annotates for it and reads the terms from the projection, which is the route an application with a genomic variant
takes. Ensembl annotates 1,264,889 pairs of a variant and a transcript; the store holds the transcript at that version
for 1,236,748.

|                           | Substitutions        | Insertions, deletions, duplications, delins |
| :------------------------ | :------------------- | :------------------------------------------ |
| Compared                  | 1,123,523            | 113,225                                     |
| Not answered by weaver    | 81                   | 423                                         |
| The same set of terms     | 1,123,437 (99.9996%) | 108,296 (96.01%)                            |
| The same most severe term | 1,123,442 (100%)     | 108,391 (96.09%)                            |

The shares are of the pairs weaver answers. In the second comparison every splice site, splice window, UTR, non-coding,
upstream and downstream term agrees on substitutions, and the differences are all of the kinds below.

### Kinds of difference

Counts are for the description's own transcript, then for every transcript. A row with two causes is counted under each.

| Kind                                                                                    | Own | Every | Cause                     |
| :-------------------------------------------------------------------------------------- | --: | ----: | :------------------------ |
| A frameshift whose first changed residue is a stop: weaver adds `stop_gained`           | 259 | 4,097 | a choice of weaver's      |
| An insertion in frame inside a codon: Ensembl states `protein_altering_variant`         |  15 |   147 | a choice of weaver's      |
| A duplication: Ensembl reads the copy before its range on the genome                    |   9 |    67 | a choice of weaver's      |
| A change to the start codon: weaver states `start_lost` alone                           |   7 |    34 | a choice of weaver's      |
| An in-frame change that makes a stop: Ensembl states `stop_gained` alone                |   4 |    50 | Ensembl's behaviour       |
| A delins: Ensembl compares it base by base and reads added bases past its range         |   3 |    28 | Ensembl's behaviour       |
| A delins that only adds residues: Ensembl states `inframe_insertion`                    |   2 |    16 | a choice of weaver's      |
| A frameshift: Ensembl adds `stop_gained` for a stop in the next codon                   |   2 |    54 | a choice of weaver's      |
| An insertion at the stop codon that loses it: Ensembl states `frameshift_variant`       |   2 |    15 | a choice of weaver's      |
| A substitution beside a base the transcript lacks: Ensembl adds `splice_region_variant` |   1 |     5 | the transcript's sequence |

Each choice has its entry in [`choices.md`](choices.md#consequence-terms). The others, in turn:

- For an in-frame deletion or delins that leaves a stop at the junction, such as `NM_001003679.3:c.286_289delinsT`,
  weaver states `stop_gained` with the in-frame term and Ensembl `stop_gained` alone.
- Ensembl compares a delins with the reference position by position, and where the delins adds bases it reads them over
  the reference bases after the range. `NM_000051.4:c.3147_3153delinsTTGCATTTTTTTA` ends at the last base of an exon;
  Ensembl states `splice_donor_variant` and `splice_donor_5th_base_variant` for it, and weaver `splice_region_variant`.
- `NM_001164277.2:c.526T>C` lies two bases before a genome base its transcript record lacks. Ensembl models that base as
  an intron of one base and states `splice_region_variant`; weaver reads an exon aligned with a gap as one exon.
- One pair carries a term outside every kind: for a duplication of eight bases at the start of the coding sequence of
  `NM_001289071.2`, Ensembl states `start_retained_variant`.

### What weaver does not answer

On the description's own transcript weaver refuses 3 of 98,424. `NM_001405666.3:c.4875C>G` is in an exon that starts
with 849 bases GRCh38 lacks, so the change is the second base of the exon on the genome and the 850th on the record.
`NM_001407571.1:c.4462_4462+1insA` is an insertion at an exon border. `NM_000179.3:c.4070_*5del` is a deletion from the
last codon through the stop codon.

On every transcript it leaves 504 of 1,236,748 pairs unanswered:

| Reason                                                                   | Pairs |
| :----------------------------------------------------------------------- | ----: |
| Across an exon border                                                    |   370 |
| The projection onto the transcript failed                                |    38 |
| Across the stop codon                                                    |    37 |
| The variant is on another scaffold than the transcript's first placement |    23 |
| A coding sequence that reads through a stop codon                        |    20 |
| Beyond the flank by the store's placement, within it by Ensembl's        |     9 |
| An open coding sequence                                                  |     4 |
| An alignment gap                                                         |     3 |

### Per term

On every transcript, for the pairs both answer: how often both state a term, weaver alone, and Ensembl alone.

| Term                                  |    Both | weaver alone | Ensembl alone |
| :------------------------------------ | ------: | -----------: | ------------: |
| `splice_acceptor_variant`             |     107 |            0 |             0 |
| `splice_donor_variant`                |     199 |            0 |            24 |
| `stop_gained`                         |  30,957 |        4,097 |            54 |
| `frameshift_variant`                  |  72,658 |            0 |            35 |
| `stop_lost`                           |     567 |           15 |             0 |
| `start_lost`                          |     859 |            0 |             0 |
| `inframe_insertion`                   |   1,903 |          147 |            44 |
| `inframe_deletion`                    |   4,533 |            0 |            14 |
| `missense_variant`                    | 565,475 |            0 |             0 |
| `protein_altering_variant`            |     285 |           66 |           147 |
| `splice_donor_5th_base_variant`       |      39 |            0 |            24 |
| `splice_region_variant`               |  29,479 |           60 |             9 |
| `splice_donor_region_variant`         |     293 |            3 |             0 |
| `splice_polypyrimidine_tract_variant` |     867 |            0 |             0 |
| `start_retained_variant`              |       0 |            0 |             3 |
| `stop_retained_variant`               |     103 |            0 |             0 |
| `synonymous_variant`                  | 247,856 |            0 |             0 |
| `coding_sequence_variant`             |       0 |            0 |            28 |
| `5_prime_UTR_variant`                 |  18,680 |            0 |             0 |
| `3_prime_UTR_variant`                 |   6,837 |           28 |             0 |
| `non_coding_transcript_exon_variant`  |  60,469 |            0 |             0 |
| `intron_variant`                      |  92,194 |            0 |            21 |
| `non_coding_transcript_variant`       |  14,667 |            0 |             0 |
| `upstream_gene_variant`               |  48,434 |            0 |             0 |
| `downstream_gene_variant`             |  85,415 |            0 |             0 |

Where the most severe term differs, it is Ensembl's `frameshift_variant` against weaver's `stop_gained` in 4,097 of
4,411 pairs, and its `protein_altering_variant` against weaver's `inframe_insertion` in 147.
