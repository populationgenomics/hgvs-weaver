# Consequence Terms

**Related:** [`PRODUCT.md`](../PRODUCT.md), the principles this design keeps;
[`choices.md`](choices.md#consequence-terms), each rule here on which Ensembl answers otherwise, with its example and
tests; [`glossary.md`](glossary.md), the words used.

## Overview

`consequence_terms` states what a `c.` or `n.` description does to its transcript, in the Sequence Ontology terms that
Ensembl's Variant Effect Predictor (VEP) reports for a transcript: `missense_variant`, `splice_donor_variant`,
`5_prime_UTR_variant` and the like. It returns every term that holds, most severe first by Ensembl's order.

Three decisions shape it.

- The terms are those of the change, not of its spelling. Where it lies and what it does to the protein are both read
  from the bases that differ between the reference and the edited sequence, so every way of writing one change has one
  answer.
- A change whose terms that reading does not settle is refused with a typed reason. No fallback term is returned in its
  place. The rules answer the plain cases only: an application that gets a refusal can analyse the change itself, and it
  cannot tell a term that was guessed from one that was read.
- The terms are Ensembl's, and where weaver's reading of a change differs from Ensembl's the difference is a recorded
  choice.

On the 98,424 ClinVar descriptions that Ensembl VEP 116 annotates on the same transcript version, weaver refuses 315,
most of them in an exon aligned to the genome with a gap. It states the same set of terms for every substitution it
answers and for 94.9% of the insertions and deletions. Most of the differences come from one recorded choice: a
frameshift that makes a stop with the bases it changes is also a `stop_gained`
([Appendix](#appendix-agreement-with-ensembl-vep)).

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

### One change, however it is spelled

One change can be written in several ways. `c.14del`, `c.16del` and `c.14_15delinsA` all take one A out of a run of
three, and `c.7+1dup` and `c.7_7+1insG` both put a G before an intron that starts with G. A caller who gets a term for
one spelling and a refusal for another cannot tell which to believe, so the terms are read from the change itself.

The change is the bases that differ between the reference and the edited sequence. A delins that writes some bases back
as they were changes only the others: `c.7+4_7+6delinsCGC` on an intron that reads `GTAAGT` rewrites `+4` and `+6` and
leaves the fifth base alone. A duplication is the insertion of a copy, by the nomenclature directly after the original.
The bases outside an exon are the genome's, so a description with an intronic position is read on the genome the
transcript is placed on, and so are the bases beside an exon's border when a change reaches it.

An insertion or deletion in a repeat has more than one position, and the positions can lie in different places: one in
the three exon bases beside an intron and the next not, or one in the exon and the next in the intron. The rule for that
is the same everywhere.

- **Inside an exon** the change is read at its 3'-most position there. That is the position `normalize` writes it at,
  and the one its protein consequence is read at, so the terms, the normalised description and the `p.` description
  agree.
- **In an intron or a flank** weaver has no rule for where a change is written: it carries an intronic description as
  given. The terms are stated when every position gives the same ones, and the change is refused when they differ.
- **At an exon border** a change that can be written on either side, such as the deletion of an exon's last G before an
  intron that starts with G, is refused, and so is an insertion between an exon's last base and the intron. Whether such
  a base ends up in the transcript depends on how the transcript is then spliced.

What the change does to the protein is read from the edited transcript's codons, by the same code that predicts the `p.`
description. One base written as another is read wherever it lies: in the start codon it is `start_lost`, and in the
stop codon `stop_lost` or `stop_retained_variant`. A change of more than one base that keeps the transcript's length, as
a delins can be, is read by its codons where none of its bases is in the start codon or the stop codon. One that changes
a base of the stop codon can change the residue before it too, and one term does not say both. A change of the
transcript's length is read by its codons only where no spelling of it touches the start codon or the stop codon, or
abuts one. At the two codons the reading would have to settle where translation then starts and ends, and `c_to_p`
answers such changes with `p.(Met1?)`, an extension or an unchanged protein. Both kinds are refused
([Refusals](#refusals)). In a UTR, clear of the codons, a length change has the UTR's term.

With that, the terms about the protein agree in kind with the `p.` description wherever both are stated: a frameshift
term beside a frameshift, `stop_gained` where the description ends in a stop, `synonymous_variant` beside `=`, an
in-frame term where residues are gained or lost with no shift. A test tries every small change around the coding
sequences of six records and holds each answer to that.

`start_retained_variant` is never stated: a substitution in the start codon changes it, and a change of length there is
refused.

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
insertion is in the splice region and the intron, not in the site: `c.88+2_88+3insC` leaves the donor's `GT` as it was.
These are Ensembl's rules, kept so that the windows mean what they mean there.

### Protein terms

For a change in the coding sequence, the term follows from what the reading finds.

| The reading finds                                                             | Term                       |
| :---------------------------------------------------------------------------- | :------------------------- |
| the start codon changed, by one base written as another                       | `start_lost`               |
| the protein unchanged, by bases written as others                             | `synonymous_variant`       |
| the protein unchanged, by a base of the stop codon written as another         | `stop_retained_variant`    |
| as many bases written as replaced, one residue or more changed                | `missense_variant`         |
| a stop made before the reference's                                            | `stop_gained`              |
| the reference's stop no longer read, by a base of it written as another       | `stop_lost`                |
| bases added or removed, not a multiple of three                               | `frameshift_variant`       |
| bases added, a multiple of three                                              | `inframe_insertion`        |
| bases removed, a multiple of three                                            | `inframe_deletion`         |
| bases replaced by another number of bases, the difference a multiple of three | `protein_altering_variant` |

`stop_gained` is stated beside `frameshift_variant`, `inframe_insertion`, `inframe_deletion` or
`protein_altering_variant` where the insertion or deletion makes the stop. The rows for bases added or removed hold
clear of the start codon and the stop codon.

### Refusals

The product principle is an answer or an error, never a guess. Each refusal below is a change weaver can read, and whose
terms depend on something it does not know, or would take rules too intricate to trust.

- **Across an exon border.** A change that covers exon bases and intron bases, one that can be written on either side of
  the border, or an insertion between an exon's last base and the base beyond it, changes how the transcript is spliced,
  and the terms follow from the splicing. VEP reports the windows it overlaps together with `coding_sequence_variant`. A
  range written from one exon into the next is the genomic range, intron included, and is refused as it is written,
  whatever a delins over it writes back. A change that removes every base of an exon, with or without the introns around
  it, is refused with them. The transcript's first and last bases are borders too: an insertion there is in the
  transcript or in its flank, and nothing says which.
- **A short intron.** Ensembl takes an intron of thirteen bases or fewer for an artefact of the placement and reads a
  change in it as exonic, so a splice term there would mean something else than it does in Ensembl's answers. A change
  in such an intron, or in the three exon bases beside it, is refused.
- **Positions that differ.** An insertion or deletion in a repeat inside an intron or a flank whose positions do not
  have the same terms: one T of a run that covers the eighteenth and the seventeenth base before an intron's end is
  outside the polypyrimidine tract at one position and inside it at the other.
- **Across the start codon.** A change of the transcript's length that touches the start codon, or that some spelling
  brings to touch or abut it: `c.-1dup` before a start codon that follows an A is also `c.1dup`. A change of more than
  one base that keeps the transcript's length and has a base in the start codon is refused with it, and so is a change
  that alters bases on both sides of the coding sequence's first base. Where translation then starts is not predicted.
- **Across the stop codon.** A change of the transcript's length that touches the stop codon, or that some spelling
  brings to touch or abut it. A length change further inside the coding sequence that leaves every residue before the
  stop as it was is refused with it: its `p.` description is an unchanged protein or an extension. So is a change of
  more than one base that keeps the transcript's length and has a base in the stop codon:
  `NM_000518.5:c.441_443delinsGTG` changes the last residue and writes the stop codon `TAA` as `TGA`.
- **An alignment gap.** An exon aligned to the genome with a gap holds bases that only one of the transcript record and
  the genome has, so a base of it is not at one distance from the exon's borders on both. Every change in such an exon
  is refused. So is an insertion or deletion in an intron that reaches the exon's border, whether or not it can be
  written into the exon: the exon's base at the border would say, and it is not read. An exon that differs from the
  genome in a base and has no gap is read on the record.
- **A stop codon the reference reads through.** A coding sequence with an in-frame `TAG` or `TAA` before its stop is a
  read-through isoform. The protein reading follows a selenocysteine `TGA` into the edited sequence and no other stop
  codon ([Open questions](#open-questions)), so a coding change on such a transcript is refused.
- **An open coding sequence, or one with no stop codon.** The record lacks its start codon or its stop codon, the
  transcript model numbers the coding sequence from a codon at which translation does not start, or it declares a last
  codon that is not a stop. Every change on such a transcript is refused, in an intron or a flank too.
- **A mitochondrial transcript.** The protein reading uses the standard genetic code, and a transcript on the
  mitochondrial genome is translated by another. The transcript model does not state a genetic code, so such a
  transcript is known by the name of the sequence it is placed on: `MT`, `chrM`, `chrMT`, `M`, or `NC_012920` or
  `NC_001807`, the RefSeq records of the human mitochondrial genome, with or without a version. Every change on it is
  refused. A transcript of an organelle under another name is read with the standard code, as `c_to_p` reads it. A
  RefSeq store holds no such transcript; an Ensembl store holds thirteen coding ones.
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
- **Reading the place at the positions a description writes.** A term such as `splice_donor_5th_base_variant` is about a
  position, and the first design read it where the description put the change, leaving it to the caller to normalise
  first. One change then had a term in one spelling and a refusal in another, and a delins was placed over bases it
  writes back. The terms of a change should not depend on which of its spellings a caller happens to hold.
- **Shifting an intronic change to one position.** The 3' rule on the genome and the 3' rule on the transcript point
  opposite ways on a minus-strand gene, and weaver's `normalize` does not move an intronic description. With no rule of
  its own to follow, weaver states the terms that hold at every position and refuses the rest.
- **Reading a length change at the start codon or the stop codon.** An earlier design read a change past the start codon
  by its codons, took one that left the whole coding sequence in place for a change of the UTR, and stated `stop_lost`
  or an in-frame term at the stop codon. Each rule answered a few changes, and some of the answers were wrong: a
  duplication in the 5'UTR was a frameshift, and an insertion that left the protein as it was was one too. Two refusals
  took the place of those rules.
- **Answering in an exon aligned with a gap, clear of the gap.** Telling that the gap lay neither in a change nor
  between it and an exon border took a walk of the alignment for every position of the change, and a second set of
  coordinates. 1,440 of 1.2 million pairs fall in such an exon.
- **Answering part of a transcript whose coding sequence is open or has no stop codon.** A change in an intron, in a
  flank or in the UTR at the other end does not depend on the missing codon, and an earlier design answered those. It
  took a check at each place a term is stated, and answered 20 of 1.2 million pairs.
- **Ensembl's terms at an exon border.** Stating `splice_donor_variant` with `coding_sequence_variant` for a deletion
  across a border would agree with VEP. It names where the change is and leaves what it does unsaid, in a form a caller
  cannot tell from an answer.

## Open questions

- **A change that can be written on either side of an exon border.** It is refused in every spelling, which is
  consistent. The refusal at an exon border takes 613 of the 113,225 insertions and deletions of the second comparison
  below: 421 insertions, 127 duplications and 65 deletions. Ensembl answers them by the position its input gives. A rule
  for which side such a change is on would answer them, and the nomenclature has none.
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
the store of RefSeq annotation RS_2024_08 with the historical set under it. The command keeps the server's answers in a
directory, each with the server, the release and the options it was asked of, and can compare from them again without
asking. It refuses a directory whose answers were asked of another release.

Of the 100,000 descriptions, 99,276 project to the genome. Of the other 724, 721 are on transcripts the store does not
hold, two are of a kind the projection does not support and one does not parse. Ensembl states terms on the
description's own transcript and version for 98,424 of the 99,276. It annotates only another version for 22, does not
hold the transcript for 407, and returns nothing for 423. Of those, 422 are repeats and identities, which weaver does
not give terms either; the last is the substitution `NM_001207033.1:c.2493G>A`, which weaver answers.

|                           | Substitutions | Insertions, deletions, duplications, delins |
| :------------------------ | :------------ | :------------------------------------------ |
| Compared                  | 92,625        | 5,799                                       |
| Refused by weaver         | 253           | 62                                          |
| The same set of terms     | 92,372 (100%) | 5,445 (94.91%)                              |
| The same most severe term | 92,372 (100%) | 5,459 (95.15%)                              |

ClinVar's descriptions in this sample are nearly all in coding sequence, so that table says little about introns, UTRs
and non-coding transcripts. A second comparison projects each genomic description onto every RefSeq transcript Ensembl
annotates for it and reads the terms from the projection, which is the route an application with a genomic variant
takes. Ensembl annotates 1,264,889 pairs of a variant and a transcript; the store holds the transcript at that version
for 1,236,748.

|                           | Substitutions    | Insertions, deletions, duplications, delins |
| :------------------------ | :--------------- | :------------------------------------------ |
| Compared                  | 1,123,523        | 113,225                                     |
| Not answered by weaver    | 1,459            | 1,084                                       |
| The same set of terms     | 1,122,064 (100%) | 107,390 (95.76%)                            |
| The same most severe term | 1,122,064 (100%) | 107,842 (96.17%)                            |

The shares are of the pairs weaver answers. In both comparisons every substitution weaver answers has Ensembl's whole
set of terms. What weaver does not answer is listed [below](#what-weaver-does-not-answer).

### Kinds of difference

The command gives a difference its kind from the protein consequence weaver reads for the description, where that
settles the cause. Counts are for the description's own transcript, then for every transcript. A pair with two causes is
counted under each.

| Kind                                                                                                                         | Own | Every | Cause                |
| :--------------------------------------------------------------------------------------------------------------------------- | --: | ----: | :------------------- |
| A frameshift that makes a stop with the bases it changes, `p.(Tyr5Ter)` or `p.(Tyr5delinsTrpTer)`: weaver adds `stop_gained` | 258 | 4,094 | a choice of weaver's |
| An insertion in frame that changes the residue it is written in: Ensembl, `protein_altering_variant`                         |  15 |   147 | a choice of weaver's |
| An in-frame change that makes a stop: Ensembl states `stop_gained` alone                                                     |   4 |    50 | Ensembl's behaviour  |

Each choice has its entry in [`choices.md`](choices.md#consequence-terms). Ensembl has no one answer for the first kind:
of the 5,446 pairs on every transcript for which weaver states `stop_gained` beside `frameshift_variant`, it states both
terms for 1,352 and `frameshift_variant` alone for the 4,094 of the table. What separates the two was not established.
For an in-frame deletion or delins that leaves a stop at the junction, such as `NM_001003679.3:c.286_289delinsT`, weaver
states `stop_gained` with the in-frame term and Ensembl `stop_gained` alone.

### Differences of no established kind

The command does not give a kind to a difference it cannot tie to the protein consequence. These are all of them, named
by the terms one side states and the other does not: 16 pairs on the description's own transcript and 462 on every
transcript.

| Own | Every | Example                                           | weaver alone                  | Ensembl alone                                                             |
| --: | ----: | :------------------------------------------------ | :---------------------------- | :------------------------------------------------------------------------ |
|   9 |   408 | `NM_000218.3:c.1029_1031dup`                      | `splice_region_variant`       | nothing more                                                              |
|   2 |    21 | `NM_000051.4:c.3147_3153delinsTTGCATTTTTTTA`      | `splice_region_variant`       | `intron_variant`, `splice_donor_5th_base_variant`, `splice_donor_variant` |
|   2 |    16 | `NM_001193503.2:c.660delinsATCC`                  | `protein_altering_variant`    | `inframe_insertion`                                                       |
|   2 |     8 | `NM_000118.4:c.222delC`                           | nothing more                  | `splice_region_variant`                                                   |
|   1 |     6 | `NM_000440.3:c.1651_1652insCATG`                  | nothing more                  | `stop_gained`                                                             |
|   0 |     3 | `NM_001367459.1:c.1891+6_1891+9delinsCTCCAGAAAGG` | `splice_donor_region_variant` | `splice_donor_5th_base_variant`, `splice_donor_variant`                   |

What is known of each, most pairs first:

- `splice_region_variant` stated by weaver alone, and the fewer pairs where Ensembl alone states it, are insertions and
  deletions in a repeat, most of them duplications. The likely cause is the rule for a repeat: weaver reads the change
  at its 3'-most position in the exon, Ensembl where its input puts it, and one of the two is in the three exon bases
  beside an intron. The command does not check this pair by pair.
- The delins with Ensembl's `splice_donor_variant` are two variants, each a delins that ends at an exon's last base and
  writes more bases than it replaces. Ensembl's terms are those of the six intron bases after the range, which fits a
  reading that lays the written bases over the reference from the range's first base on. This was not checked in
  Ensembl's code.
- A delins that only adds residues is an `inframe_insertion` to Ensembl and a `protein_altering_variant` to weaver,
  which names a change by the bases it adds and removes.
- Ensembl's `stop_gained` beside a frameshift is `NM_000440.3:c.1651_1652insCATG`, `p.(Lys551ThrfsTer2)`: the second new
  residue is a stop, which weaver leaves to the frameshift.
- `NM_001367459.1:c.1891+6_1891+9delinsCTCCAGAAAGG` is a delins of the sixth to the ninth base of an intron. Ensembl
  states the donor and its fifth base, which the range does not cover. The cause is not known.

### What weaver does not answer

On the description's own transcript weaver refuses 315 of 98,424: 253 substitutions and 62 insertions and deletions.

- 267 lie in an exon aligned to the genome with a gap. `NM_001405666.3:c.4875C>G` is in an exon that starts with 849
  bases GRCh38 lacks, so the change is the second base of the exon on the genome and the 850th on the record.
- 20 are at the start codon: 19 changes of length, such as `NM_000517.6:c.1del` and `NM_000033.4:c.-16_10del`, and the
  inversion `NM_001540.5:c.2_3inv`, which writes two bases of the start codon as others. Ensembl states `start_lost` for
  it.
- 17 can be written on either side of an exon border, or are insertions at one: duplications of an exon's last base or
  bases, such as `NM_000203.5:c.164dup`, deletions such as `NM_000548.5:c.2358_2359del`, and insertions such as
  `NM_001407571.1:c.4462_4462+1insA`.
- 11 are changes of length at the stop codon, such as `NM_000179.3:c.4070_*5del` and `NM_000249.4:c.2271_*3dup`.

On every transcript it leaves 2,543 of 1,236,748 pairs unanswered:

| Reason                                                                      | Pairs |
| :-------------------------------------------------------------------------- | ----: |
| An exon aligned to the genome with a gap                                    | 1,440 |
| Across an exon border, or written on either side of one                     |   613 |
| A change of length, or of more than one base, at the stop codon             |   144 |
| Positions in an intron or a flank that differ in their terms                |   142 |
| A change of length, or of more than one base, at the start codon            |   100 |
| The projection onto the transcript failed                                   |    38 |
| The variant is on a scaffold, and the store places the transcript elsewhere |    23 |
| A coding sequence that reads through a stop codon                           |    20 |
| A coding sequence not declared to end at a stop codon                       |    18 |
| An open coding sequence                                                     |     4 |
| Beyond the flank by the store's placement, within it by Ensembl's           |     1 |

The failed projections are on four `XM_` transcripts whose coding sequence is open at its 5' end: no position can be
numbered from a start codon the record lacks. The coding sequences not declared to end at a stop codon are those of
three transcripts of OAZ3 and three of PEG10, such as `NM_015068.3`: both genes are translated with a ribosomal
frameshift, and the declared coding sequence is not a whole number of codons. The variants on a scaffold are on an
alternate scaffold (`NT_` or `NW_`) and five transcripts that the store places on the chromosome; the projection reads
the chromosome at the scaffold's coordinate and stops at a base that is not the one written. The last row is
`NC_000001.11:g.41584672T>A` on `NM_001415000.1`: the store places one exon of that transcript, and the variant is
44,077 bases past it, where Ensembl places the whole transcript and has the variant downstream of it.

### Per term

On every transcript, for the pairs both answer: how often both state a term, weaver alone, and Ensembl alone.

| Term                                  |    Both | weaver alone | Ensembl alone |
| :------------------------------------ | ------: | -----------: | ------------: |
| `splice_acceptor_variant`             |     107 |            0 |             0 |
| `splice_donor_variant`                |     197 |            0 |            24 |
| `stop_gained`                         |  30,945 |        4,094 |             6 |
| `frameshift_variant`                  |  72,366 |            0 |             0 |
| `stop_lost`                           |     544 |            0 |             0 |
| `start_lost`                          |     788 |            0 |             0 |
| `inframe_insertion`                   |   1,899 |          147 |            16 |
| `inframe_deletion`                    |   4,529 |            0 |             0 |
| `missense_variant`                    | 564,771 |            0 |             0 |
| `protein_altering_variant`            |     284 |           66 |           147 |
| `splice_donor_5th_base_variant`       |      38 |            0 |            24 |
| `splice_region_variant`               |  29,151 |          429 |             8 |
| `splice_donor_region_variant`         |     291 |            3 |             0 |
| `splice_polypyrimidine_tract_variant` |     859 |            0 |             0 |
| `stop_retained_variant`               |      95 |            0 |             0 |
| `synonymous_variant`                  | 247,572 |            0 |             0 |
| `5_prime_UTR_variant`                 |  18,618 |            0 |             0 |
| `3_prime_UTR_variant`                 |   6,706 |            0 |             0 |
| `non_coding_transcript_exon_variant`  |  60,180 |            0 |             0 |
| `intron_variant`                      |  92,056 |            0 |            21 |
| `non_coding_transcript_variant`       |  14,665 |            0 |             0 |
| `upstream_gene_variant`               |  48,420 |            0 |             0 |
| `downstream_gene_variant`             |  85,412 |            0 |             0 |

Where the most severe term differs, it is Ensembl's `frameshift_variant` against weaver's `stop_gained` in 4,094 of
4,299 pairs, and its `protein_altering_variant` against weaver's `inframe_insertion` in 147.
