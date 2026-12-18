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
  place.
- The terms are Ensembl's, and where weaver's reading of a change differs from Ensembl's the difference is a recorded
  choice.

On the 98,424 ClinVar descriptions that Ensembl VEP 116 annotates on the same transcript version, weaver refuses 19. It
states the same set of terms for 92,623 of the 92,624 substitutions it answers and for 94.8% of the insertions and
deletions. Most of the differences come from one recorded choice: a frameshift whose first changed residue is a stop is
also a `stop_gained` ([Appendix](#appendix-agreement-with-ensembl-vep)).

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

One change can be written in several ways. `c.4del`, `c.6del` and `c.4_5delinsA` all take one A out of a run of three,
and `c.7+1dup` and `c.7_7+1insG` both put a G before an intron that starts with G. A caller who gets a term for one
spelling and a refusal for another cannot tell which to believe, so the terms are read from the change itself.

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
description. Where translation starts decides how. A change whose 3'-most position lies past the start codon leaves
translation starting where it did, and is read by its codons: `c.-2_5dup` is a frameshift. A change that reaches no
further than the start codon and leaves the whole coding sequence as it was, with more or fewer bases before it, is a
`5_prime_UTR_variant` and never `start_lost`: `c.-1del` before a start codon whose first base repeats the base before it
removes one base of the 5'UTR. Any other change to the start codon is `start_lost`. At the other end, a change after
which the record still reads everything through the stop codon is a `3_prime_UTR_variant`.

`stop_retained_variant` is stated for a change in the stop codon that leaves the protein and its stop as they were.
`start_retained_variant` is never stated: a change that leaves the first codon in place lies before it or after it.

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

- **Across an exon border.** A change that covers exon bases and intron bases, one that can be written on either side of
  the border, or an insertion between an exon's last base and the base beyond it, changes how the transcript is spliced,
  and the terms follow from the splicing. VEP reports the windows it overlaps together with `coding_sequence_variant`. A
  range written from one exon into the next is the genomic range, intron included; a delins that writes its exon bases
  back is the deletion of the intron and is answered as that. An insertion written between two exons names no one place
  on the genome. The transcript's first and last bases are borders too: an insertion there is in the transcript or in
  its flank, and nothing says which.
- **A whole exon.** A change that removes every base of an exon, with or without the introns around it.
- **A short intron.** Ensembl takes an intron of thirteen bases or fewer for an artefact of the placement and reads a
  change in it as exonic, so a splice term there would mean something else than it does in Ensembl's answers. A change
  in such an intron, or in the three exon bases beside it, is refused.
- **Positions that differ.** An insertion or deletion in a repeat inside an intron or a flank whose positions do not
  have the same terms: one T of a run that covers the eighteenth and the seventeenth base before an intron's end is
  outside the polypyrimidine tract at one position and inside it at the other.
- **Across the start codon.** A change that alters the 5'UTR and the coding sequence together and leaves the start codon
  in place: the protein consequence is `p.?`, which says nothing of the coding base.
- **Across the stop codon.** A change that alters the stop codon so that the stop is lost and also changes a residue
  before it, or an insertion or deletion at the stop codon that changes the protein and neither loses the stop nor only
  adds residues in frame before it. Whether the frame is kept means nothing once the count of bases includes the stop
  codon or the 3'UTR.
- **An alignment gap.** A change that touches bases only one of the transcript record and the genome holds is not one
  change on both sequences. Where such bases lie between a change and an exon border, the change is beside the border on
  one sequence and not on the other, and `splice_region_variant` cannot be decided.
- **A stop codon the reference reads through.** A coding sequence with an in-frame `TAG` or `TAA` before its stop is a
  read-through isoform. The protein reading follows a selenocysteine `TGA` into the edited sequence and no other stop
  codon ([Open questions](#open-questions)), so a coding change on such a transcript is refused.
- **An open coding sequence, or one with no stop codon.** The record lacks its start codon or its stop codon, or the
  transcript model declares a last codon that is not a stop. A change is refused when its terms depend on the missing
  codon: a coding change, a position numbered from the missing codon, a change after a coding sequence whose end is not
  known. A change in an intron, in the UTR at the other end, or in a flank is answered.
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
- **Ensembl's terms at an exon border.** Stating `splice_donor_variant` with `coding_sequence_variant` for a deletion
  across a border would agree with VEP. It names where the change is and leaves what it does unsaid, in a form a caller
  cannot tell from an answer.

## Open questions

- **Mitochondrial transcripts.** The protein reading uses the standard genetic code, and a transcript model does not say
  which code its record is translated by. A transcript on the mitochondrial genome is therefore read wrongly, here and
  in `c_to_p`. A RefSeq store holds no such transcripts; an Ensembl store holds thirteen coding ones. Refusing them
  needs a field in the transcript model.
- **A change that can be written on either side of an exon border.** It is refused in every spelling, which is
  consistent and costs 613 of the 113,225 insertions and deletions of the second comparison below. Most are a
  duplication or deletion of an exon's last base where the intron starts with the same base. Ensembl answers them by the
  position its input gives. A rule for which side such a change is on would answer them, and the nomenclature has none.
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
directory named for the release and can compare from them again without asking; a later release is asked afresh, and its
answers can differ.

Of the 100,000 descriptions, 99,276 project to the genome; the rest are on transcripts the store does not hold. Ensembl
states terms on the description's own transcript and version for 98,424 of them. It annotates only another version for
22, does not hold the transcript for 407, and returns nothing for 423, which are repeats and identities that weaver does
not give terms either.

|                           | Substitutions    | Insertions, deletions, duplications, delins |
| :------------------------ | :--------------- | :------------------------------------------ |
| Compared                  | 92,625           | 5,799                                       |
| Refused by weaver         | 1                | 18                                          |
| The same set of terms     | 92,623 (99.999%) | 5,479 (94.78%)                              |
| The same most severe term | 92,624 (100%)    | 5,495 (95.05%)                              |

ClinVar's descriptions in this sample are nearly all in coding sequence, so that table says little about introns, UTRs
and non-coding transcripts. A second comparison projects each genomic description onto every RefSeq transcript Ensembl
annotates for it and reads the terms from the projection, which is the route an application with a genomic variant
takes. Ensembl annotates 1,264,889 pairs of a variant and a transcript; the store holds the transcript at that version
for 1,236,748.

|                           | Substitutions        | Insertions, deletions, duplications, delins |
| :------------------------ | :------------------- | :------------------------------------------ |
| Compared                  | 1,123,523            | 113,225                                     |
| Not answered by weaver    | 79                   | 800                                         |
| The same set of terms     | 1,123,439 (99.9996%) | 107,596 (95.70%)                            |
| The same most severe term | 1,123,444 (100%)     | 108,062 (96.12%)                            |

The shares are of the pairs weaver answers. In the second comparison, every substitution weaver answers has Ensembl's
most severe term, and all but 5 have its whole set of terms: the 5 are one variant on five transcripts, the last row of
[the pairs with no established kind](#differences-with-no-established-kind). The 79 substitutions and 800 insertions and
deletions weaver does not answer are listed [below](#what-weaver-does-not-answer).

### Kinds of difference

The command gives a difference its kind from what weaver read, not from the terms alone: the protein consequence of the
description, and whether weaver read the change at another position than the one it is written at. Counts are for the
description's own transcript, then for every transcript. A pair with two causes is counted under each.

| Kind                                                                                                 | Own | Every | Cause                |
| :--------------------------------------------------------------------------------------------------- | --: | ----: | :------------------- |
| A frameshift whose first changed residue is a stop, `p.(Tyr5Ter)`: weaver adds `stop_gained`         | 248 | 4,024 | a choice of weaver's |
| A frameshift that writes residues and then a stop, `p.(Tyr5delinsTrpTer)`: weaver adds `stop_gained` |  10 |    71 | a choice of weaver's |
| An insertion or deletion with more than one position: weaver reads the 3'-most in its exon           |  10 |   412 | a choice of weaver's |
| An insertion in frame that changes the residue it is written in: Ensembl, `protein_altering_variant` |  15 |   147 | a choice of weaver's |
| An in-frame change whose first changed residue is a stop: Ensembl states `stop_gained` alone         |   4 |    50 | Ensembl's behaviour  |
| A change to the start codon, `p.(Met1?)`: weaver states `start_lost` alone                           |   7 |    32 | a choice of weaver's |
| A change across the stop codon that leaves the protein, `p.(Ter757=)`: weaver, `3_prime_UTR_variant` |   1 |    28 | a choice of weaver's |
| A delins that only adds residues: Ensembl states `inframe_insertion`                                 |   2 |    16 | a choice of weaver's |
| An insertion or deletion in the stop codon that loses it: Ensembl states `frameshift_variant`        |   2 |    15 | a choice of weaver's |
| A frameshift whose second new residue is a stop, `fsTer2`: Ensembl adds `stop_gained`                |   1 |     6 | a choice of weaver's |
| A change written into the start codon that leaves the coding sequence: weaver, `5_prime_UTR_variant` |   0 |     2 | a choice of weaver's |

Each choice has its entry in [`choices.md`](choices.md#consequence-terms). Three rows need a word more.

- The third row is the rule for a repeat. In 373 of its 412 pairs the genomic description, projected onto the
  transcript, is not at its 3'-most position there; 368 of those are duplications. Ensembl reads the change where its
  input puts it and weaver at the other end of the repeat, and one of the two is in the three exon bases beside an
  intron. In the other 39 the description is a duplication at its 3'-most position. A duplication always has a second
  position, before the bases it copies, and on all 39 the two sides differ in `splice_region_variant`.
- For an in-frame deletion or delins that leaves a stop at the junction, such as `NM_001003679.3:c.286_289delinsT`,
  weaver states `stop_gained` with the in-frame term and Ensembl `stop_gained` alone.
- `NM_000249.4:c.2271_*3dup` copies the end of the coding sequence, the stop codon and three bases of the 3'UTR, and the
  copy goes in after those three bases. The record still reads the whole coding sequence and its stop, so weaver states
  `3_prime_UTR_variant`. Ensembl reads the copy before the range and states `inframe_insertion` and
  `coding_sequence_variant`. The 28 pairs are this one variant on 28 transcripts.

### Differences with no established kind

The command does not give a kind to a difference it cannot trace to a cause. These are all of them: 4 pairs on the
description's own transcript and 34 on every transcript, from six variants.

| Pairs | Example                                           | weaver                        | Ensembl                                                                   |
| ----: | :------------------------------------------------ | :---------------------------- | :------------------------------------------------------------------------ |
|    21 | `NM_000051.4:c.3147_3153delinsTTGCATTTTTTTA`      | `splice_region_variant`       | `splice_donor_variant`, `splice_donor_5th_base_variant`, `intron_variant` |
|     4 | `NM_000390.4:c.42_47delinsGGGAA`                  | `splice_region_variant`       | no splice term                                                            |
|     3 | `NM_001367459.1:c.1891+6_1891+9delinsCTCCAGAAAGG` | `splice_donor_region_variant` | `splice_donor_variant`, `splice_donor_5th_base_variant`                   |
|     1 | `NM_001289071.2:c.2_9dup`                         | no start term                 | `start_retained_variant`                                                  |
|     5 | `NM_001164277.2:c.526T>C`                         | no splice term                | `splice_region_variant`                                                   |

The columns give the terms one side states and the other does not; the coding terms agree, but for the fourth row's
`stop_gained`, which is the first kind above. What is known of each:

- The first row is two variants, each a delins that ends at an exon's last base and writes more bases than it replaces.
  Ensembl's terms are those of the six intron bases after the range, which fits a reading that lays the written bases
  over the reference from the range's first base on. This was not checked in Ensembl's code.
- `NM_000390.4:c.42_47delinsGGGAA` replaces `AGGGAC` in an exon that ends at c.49, so it rewrites c.47, the third base
  from the border. Why Ensembl states no `splice_region_variant` is not known.
- The third row is a delins of the sixth to the ninth base of an intron, on three transcripts. Ensembl states the donor
  and its fifth base, which the range does not cover. The cause is not known.
- `NM_001289071.2:c.2_9dup` copies eight bases from the start codon's second base on, and the copy goes in after the
  start codon, which stays as it was. weaver reads a frameshift whose first changed residue is a stop.
- `NM_001164277.2:c.526T>C` lies two bases before a genome base its transcript record lacks. Ensembl models that base as
  an intron of one base and states `splice_region_variant`; weaver reads an exon aligned with a gap as one exon. The
  same variant is the row on five transcripts.

### What weaver does not answer

On the description's own transcript weaver refuses 19 of 98,424. Seventeen are insertions or deletions that can be
written on either side of an exon border, or insertions at one: eleven duplications of an exon's last base or bases,
such as `NM_000203.5:c.164dup`, three deletions such as `NM_000548.5:c.2358_2359del`, and three insertions such as
`NM_001407571.1:c.4462_4462+1insA`. `NM_000179.3:c.4070_*5del` is a deletion from the last codons through the stop
codon. `NM_001405666.3:c.4875C>G` is in an exon that starts with 849 bases GRCh38 lacks, so the change is the second
base of the exon on the genome and the 850th on the record.

On every transcript it leaves 879 of 1,236,748 pairs unanswered:

| Reason                                                                      | Pairs |
| :-------------------------------------------------------------------------- | ----: |
| Across an exon border, or written on either side of one                     |   613 |
| Positions in an intron or a flank that differ in their terms                |   142 |
| The projection onto the transcript failed                                   |    38 |
| Across the stop codon                                                       |    37 |
| The variant is on a scaffold, and the store places the transcript elsewhere |    23 |
| A coding sequence that reads through a stop codon                           |    20 |
| An alignment gap                                                            |     3 |
| An open coding sequence                                                     |     2 |
| Beyond the flank by the store's placement, within it by Ensembl's           |     1 |

The 38 failed projections are on four `XM_` transcripts whose coding sequence is open at its 5' end: no position can be
numbered from a start codon the record lacks. The 23 are variants on an alternate scaffold (`NT_` or `NW_`) and five
transcripts that the store places on the chromosome; the projection reads the chromosome at the scaffold's coordinate
and stops at a base that is not the one written. The last row is `NC_000001.11:g.41584672T>A` on `NM_001415000.1`: the
store places one exon of that transcript, and the variant is 44,077 bases past it, where Ensembl places the whole
transcript and has the variant downstream of it.

### Per term

On every transcript, for the pairs both answer: how often both state a term, weaver alone, and Ensembl alone.

| Term                                  |    Both | weaver alone | Ensembl alone |
| :------------------------------------ | ------: | -----------: | ------------: |
| `splice_acceptor_variant`             |     107 |            0 |             0 |
| `splice_donor_variant`                |     197 |            0 |            24 |
| `stop_gained`                         |  30,957 |        4,095 |             6 |
| `frameshift_variant`                  |  72,443 |            0 |            35 |
| `stop_lost`                           |     567 |           15 |             0 |
| `start_lost`                          |     857 |            0 |             2 |
| `inframe_insertion`                   |   1,903 |          147 |            44 |
| `inframe_deletion`                    |   4,531 |            0 |            14 |
| `missense_variant`                    | 565,475 |            0 |             0 |
| `protein_altering_variant`            |     285 |           66 |           147 |
| `splice_donor_5th_base_variant`       |      38 |            0 |            24 |
| `splice_region_variant`               |  29,166 |          429 |            13 |
| `splice_donor_region_variant`         |     291 |            3 |             0 |
| `splice_polypyrimidine_tract_variant` |     859 |            0 |             0 |
| `start_retained_variant`              |       0 |            0 |             3 |
| `stop_retained_variant`               |     103 |            0 |             0 |
| `synonymous_variant`                  | 247,856 |            0 |             0 |
| `coding_sequence_variant`             |       0 |            0 |            28 |
| `5_prime_UTR_variant`                 |  18,668 |            2 |             0 |
| `3_prime_UTR_variant`                 |   6,837 |           28 |             0 |
| `non_coding_transcript_exon_variant`  |  60,460 |            0 |             0 |
| `intron_variant`                      |  92,057 |            0 |            21 |
| `non_coding_transcript_variant`       |  14,665 |            0 |             0 |
| `upstream_gene_variant`               |  48,434 |            0 |             0 |
| `downstream_gene_variant`             |  85,417 |            0 |             0 |

Where the most severe term differs, it is Ensembl's `frameshift_variant` against weaver's `stop_gained` in 4,095 of
4,363 pairs, and its `protein_altering_variant` against weaver's `inframe_insertion` in 147.
